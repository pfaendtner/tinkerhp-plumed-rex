# Design

How the exchange is implemented and where it stops. Evidence that it works is in [VALIDATION.md](VALIDATION.md).

## What was missing upstream

Tinker-HP 1.3 GPU (commit `505c87bd`) starts *n* replicas with the key `REPLICAS n`, one or more MPI processes each,
and its PLUMED interface passes the inter-replica communicator to PLUMED (`GREX setMPIFIntercomm`, `GREX init`). That
is enough for `@replicas:` inputs and for multiple-walker metadynamics. No exchange is ever attempted: none of
PLUMED's exchange calls (`GREX savePositions`, `setPartner`, `calculate`, `shareAllDeltaBias`, `getDeltaBias`) appears
in the source, and there is no code that moves a configuration from one replica to another.

## What the patch does

**Scheme.** Every `PLUMED-REX n` steps, neighbouring replicas are paired, alternating between (0,1)(2,3)… and
(1,2)(3,4)… as in GROMACS. For a pair (*i*, *j*) PLUMED returns, for each replica, the change of its own bias if it
were given the partner's configuration, ΔV_i = V_i(x_j) − V_i(x_i). The pair is exchanged with probability
min(1, exp(−(ΔV_i + ΔV_j)/kT)). Replica *i* keeps bias *i*; configurations move.

**Same decision everywhere, no extra messages.** PLUMED shares all ΔV among replicas. Every replica runs the same
random stream (MRG32k3a, L'Ecuyer 1999, same seed, one number per pair per attempt), so all replicas reach the same
decision independently.

**The swap is an in-memory restart.** Tinker-HP's restart state is the box, positions, velocities and the two
acceleration arrays of the multiple-time-step integrator (`a` slow, `aalt` fast). Partners exchange exactly that with
`MPI_Sendrecv`, then run the same list rebuild sequence Tinker-HP runs after reading a restart file.

**Bias force.** The slow acceleration contains the PLUMED force of the replica it came from. The sender also sends
that force; the receiver removes it and adds its own bias force at the new positions, which it gets from PLUMED
(`prepareCalc` + `performCalcNoUpdate`: forces only, no hill deposited, nothing printed). No extra force-field
evaluation is needed.

**Polarization predictor.** The history of induced dipoles belongs to the old configuration and is cleared.

**Refusals.** The run stops with a message for: several MPI processes per replica, single-precision dynamics, no
thermostat, constant pressure, RATTLE, integrators other than VERLET, RESPA, BAOAB, BAOABRESPA.

**Log.** Each replica writes `<name>_repsNNN_rex.log`: one `E` record per pair decision (attempt, step, PLUMED step,
pair, both ΔV, Δ/kT, random number, accepted) and one `S` record per swap it carried out (bias before, bias predicted
by PLUMED, bias found afterwards, change of bias force). The tests below are built on these records.

**Wrapping (`PLUMED-WRAPMOL`).** See "Upstream problem" in [VALIDATION.md](VALIDATION.md#upstream-problem-molecules-are-not-wrapped-when-plumed-is-active).

## Limits and caveats

- One MPI process (one GPU context) per replica. Several replicas can share a GPU.
- Constant volume with a thermostat only. Tinker-HP stops a constant-energy run when the total energy jumps
  ("brutal shift in Total Energy"), which a legitimate swap causes; the patch therefore requires a thermostat.
- RESPA is the only integrator tested. VERLET, BAOAB and BAOABRESPA are accepted because the bias force enters them
  the same way, but they have not been run.
- BAOAB-RESPA1 and the other multi-level integrators, RATTLE and constant pressure are refused.
- Exchanges are between neighbours only, and only bias (Hamiltonian) exchange through PLUMED: no temperature ladder.
- Restart: a restart file written at an exchange step holds the state before the swap. This is a valid state of the
  ensemble; the exchange of that step is simply not applied on restart. Give each restarted segment a new
  `PLUMED-REX-SEED`, or the random stream repeats.
- With `PLUMED-WRAPMOL`, collective variables that need whole molecules across the boundary should use PLUMED's
  `WHOLEMOLECULES`.
- Tested on one system (216 waters), one GPU type (L40S), one compiler (NVHPC 26.1), PLUMED 2.7.0-dev as bundled.
- GPU runs are not bit-reproducible; all tests are statistical or tolerance-based by design.

- Restarting in the same directory: all replicas share one PLUMED log file, and PLUMED aborts when they all try to
  back up an existing one at the same moment. Rename or remove the old PLUMED log before a restart. (Upstream
  behaviour, independent of the patch.)
