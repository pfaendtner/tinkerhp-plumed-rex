# Replica exchange between PLUMED biases in Tinker-HP: implementation and evidence

Jim Pfaendtner (North Carolina State University), with Claude Fable 5.2 (`claude-fable-5-2`, Anthropic) as coding
agent. Draft of 2026-12-01. Every number below is printed by a script in `analysis/` from files in `results/raw`;
[PROVENANCE.md](PROVENANCE.md) maps each one to its script and data.

## Summary

| Question | Test | Result |
|---|---|---|
| Does the patch change anything when its keywords are absent? | E0 | No: identical first step; separates from an unpatched run as two unpatched runs separate from each other |
| Are the decisions right? | U1–U6, E1 | 700 of 700 decisions follow the Metropolis rule with the reference random stream; PLUMED's bias differences equal the analytic values to 4×10⁻¹³ kcal/mol |
| Is every accepted swap carried out, and nothing else? | E1 | 327 accepted pairs, 654 swap records; after a swap each replica holds its partner's configuration (bias equal to prediction to 9×10⁻¹⁶ kcal/mol) |
| Does it work with a time-dependent bias? | E1m | Yes: 7 of 7 checks with metadynamics added |
| Are the forces after a swap the forces of the new state? | E2 | Yes: 48 states, stored forces equal an independent gradient to 0.007 kcal/mol/Å while the bias force changed by up to 1.9 |
| Does a swap leak energy? | E3 | No: drift −0.065 kcal/mol/ps with 1,611 accepted swaps, −0.042 without |
| Would the tests notice a wrong exchange? | E2-F1, E3-F2 | Yes: both deliberately broken variants are detected |
| Does it sample the right distribution, and better? | E4 | **Pending** (runs done, not analysed) |
| Upstream wrapping problem | B1, B2 | Static proof with unmodified binaries: 41 kcal/mol energy error for a periodic image. Dynamics: **pending** |

## 1. What was missing

Tinker-HP 1.3 GPU (commit `505c87bd`) starts *n* replicas with the key `REPLICAS n`, one or more MPI processes each,
and its PLUMED interface passes the inter-replica communicator to PLUMED (`GREX setMPIFIntercomm`, `GREX init`). That
is enough for `@replicas:` inputs and for multiple-walker metadynamics. No exchange is ever attempted: none of
PLUMED's exchange calls (`GREX savePositions`, `setPartner`, `calculate`, `shareAllDeltaBias`, `getDeltaBias`) appears
in the source, and there is no code that moves a configuration from one replica to another.

## 2. What the patch does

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

**Wrapping (`PLUMED-WRAPMOL`).** See section 5.

## 3. Test system

Tinker-HP's bundled `watersmall` example: 216 AMOEBA water molecules, cubic box 18.643 Å, 298 K, RESPA 2 fs (1 fs in
E3), one NVIDIA L40S for all replicas. Collective variable: distance *d* between two tagged oxygens (atoms 1 and 13).
Eight replicas, harmonic restraints at 0.26, 0.30, …, 0.54 nm, κ = 2000 kJ/mol/nm². Water was chosen because it ships
with the code, every reader can run it, and the answer for E4 is known independently (the O–O radial distribution
function).

## 4. Evidence

### U1–U6: unit tests of the decision logic (no Tinker-HP)

The decision logic is one include file compiled into Tinker-HP and into a stand-alone test program
(`tests/unit`, run by `pytest`). Output: `tests/unit/unit_test_output.txt`.

| Test | Result |
|---|---|
| Random numbers vs an independent exact-integer Python implementation, 20 values | max deviation 0 |
| Uniformity, 10⁵ numbers | mean 0.499859, variance 0.083332 (1/12 = 0.083333), χ²(99) = 93.9 |
| Same seed → same stream; different seeds → different | 0 differences; 0 coincidences |
| Pairing for 1–64 replicas | 0 violations (partner symmetric, neighbours only, each replica at most once) |
| Acceptance frequency vs exp(−Δ) for Δ = 0.1, 1, 3; Δ ≤ 0; NaN rejected | max \|z\| 0.59 |
| Six harmonic oscillators on a ladder, exact local sampling + exchange: mean and variance per replica vs analytic | max \|z\| 0.61; acceptance 0.396 (analytic erfc(0.6) = 0.396) |

### E0: the patch is inert without its keywords

Same start, 500 steps, restraint on, no new keyword: two runs of the unpatched binary and one of the patched binary.
The GPU code is not bit-reproducible, so identical runs separate chaotically; the patched run has to separate no
faster. `results/tables/e0_inert.txt`:

| First N steps | max \|d\| difference, unpatched vs unpatched (nm) | patched vs unpatched (nm) |
|---|---|---|
| 1 | 0 | 0 |
| 10 | 1.7×10⁻¹⁰ | 8.3×10⁻¹⁰ |
| 100 | 4.2×10⁻⁸ | 3.5×10⁻⁸ |
| 200 | 1.2×10⁻⁷ | 4.9×10⁻⁷ |
| 500 | 2.7×10⁻³ | 1.2×10⁻³ |

### E1: bookkeeping (20 ps, attempt every 50 steps, 700 pair decisions)

`results/tables/e1_bookkeeping.txt`, 9 of 9 checks pass:

| Check | Number |
|---|---|
| All 8 replica logs contain the same decisions | max difference 0 |
| Random numbers = MRG32k3a of the seed (Python reference) | max deviation 1.1×10⁻¹⁶ over 700 |
| Decision = Metropolis rule | 0 of 700 differ (182 with Δ ≤ 0; 145 accepted with Δ > 0) |
| PLUMED's ΔV = analytic harmonic value from the distances in COLVAR | max deviation 3.6×10⁻¹³ kcal/mol over 1,400 values (ΔV up to 4.84) |
| Pairing alternates as designed | 0 of 200 attempts wrong |
| One swap executed on each side of every accepted pair | 327 pairs, 654 swap records |
| Bias found after the swap = bias PLUMED predicted | max deviation 8.9×10⁻¹⁶ kcal/mol |
| … = own bias evaluated on the partner's distance (COLVAR) | max deviation 2.4×10⁻¹³ kcal/mol |
| One step later *d* continues from the partner's *d* (accepted) or the replica's own (rejected) | ≤ 0.0042 nm and ≤ 0.0039 nm, while accepted swaps move *d* by up to 0.115 nm |

Acceptance per neighbouring pair: 0.70, 0.55, 0.29, 0.34, 0.49, 0.43, 0.47.

### E1m: the same with a time-dependent bias

Well-tempered metadynamics on a second distance is added to every replica (10 ps, 350 decisions).
`results/tables/e1m_bookkeeping_metad.txt`: 7 of 7 checks pass; 199 accepted pairs, 398 swap records; bias after the
swap equals PLUMED's prediction to 1.3×10⁻¹⁵ kcal/mol. (The two checks against the analytic harmonic value do not
apply to a metadynamics bias.)

### E2: forces after a swap

The first six swaps of every replica in E1 were dumped (positions, velocities, both acceleration arrays, PLUMED
forces): 48 states. For each, the force stored by the patch (−m·(a + aalt), units converted) is compared with the
analytic gradient of the same structure from Tinker-HP's separate `testgrad` program plus the replica's own restraint
force computed by hand. `results/tables/e2_forces.txt`:

| Quantity | Value (kcal/mol/Å) |
|---|---|
| Largest deviation, any atom, 48 states | 0.0069 |
| Force scale | max 130, rms 18 |
| Bias-force change at the swap (what the correction has to get right) | 1.15 to 1.91 |
| PLUMED force used vs analytic restraint force | 7×10⁻¹³ |

The residual 0.007 is the convergence of the induced dipoles (MD and `testgrad` solve them independently); it is the
same on restrained and unrestrained atoms.

**Negative control F1** (`PLUMED-REX-FAULT 1`: the partner's bias force is left in). Same test, 24 states: deviation
on the two restrained atoms 1.175 to 1.909, equal to the bias-force difference (1.175 to 1.908); all other atoms
0.0035. The test finds the fault, with the right size, on the right atoms.

### E3: energy balance

With a restraint that does not depend on time, and no thermostat action, each replica conserves its energy between
swaps, and a swap changes the total over all replicas by a known amount (the logged bias changes). So

Q(t) = Σ_replicas (E_Tinker + V_bias) − Σ_accepted swaps (logged ΔV)

must be constant up to integrator drift. Runs: 20 ps, 1 fs, attempt every 20 steps; thermostat coupling time 10⁹ ps
(see section 6 for why not plain NVE). `results/tables/e3_energy.txt`, figure `results/raw/e3/e3_energy.png`:

| Run | Accepted swaps | Drift of Q (kcal/mol/ps) | Scatter of 0.2 ps block means (kcal/mol) |
|---|---|---|---|
| No exchange | 0 | −0.042 | 0.38 |
| Exchange | 1,611 | −0.065 | 0.44 |
| Exchange, swap terms left out of Q | 1,611 | – | 3.51 |
| F2: neighbour lists not rebuilt after a swap | 138 | +3,407 | 79; run died at step 1,719 |

For scale, the kinetic energy of the eight replicas is 4,605 kcal/mol. The third row shows the test is sensitive: the
balance closes only when the logged swap terms are included. The stale-bias-force fault F1 acts for half a step and
is not visible in the energy (drift −0.043); it is the force test E2 that catches it.

![Energy balance](results/raw/e3/e3_energy.png)

### E4: sampling — pending

Design: 500 ps per replica with exchange every 100 steps (two chained 250 ps segments, which also tests restart),
the same 500 ps without exchange, and 1 ns unbiased. Checks: (i) free energy along *d* from the eight windows with
exchange, without exchange, and −kT ln g_OO(r) from the unbiased run agree within their errors; (ii) measured
acceptance equals the acceptance predicted from the window histograms; (iii) replicas make round trips through the
ladder. The runs finished on the cluster (jobs 2179609, 2179610); the data have not been collected or analysed.

## 5. An upstream problem found during testing: molecules are not wrapped when PLUMED is active

**Observation.** The first engine tests crashed, and so did the control *without* exchange, and so did eight replicas
on the unmodified binary (job 2179778).

**Cause.** `bounds.f90` wraps each molecule into the box every time the lists are rebuilt, except when PLUMED is
active: then it only shifts the whole system by its centre of mass, so that PLUMED sees unbroken trajectories.
Individual molecules then diffuse out of the box without limit. The GPU neighbour-list code assigns atoms to cells
with a single-image fold (`image_orth_inl`), which is correct only up to one box length outside. An atom further out
gets the wrong cell, and the forces are silently wrong.

**B1, static proof with the unmodified binaries** (job 2179857; no dynamics, no PLUMED keyword needed). One water of
the example structure is translated by whole box lengths. All four structures are the same periodic configuration and
must give the same energy:

| Shift of one water | Total potential energy (kcal/mol) |
|---|---|
| none | −1923.7494 |
| +1 box length | −1923.7494 |
| +2 box lengths | −1964.6077 |
| −2 box lengths | −1964.6077 |

In the first-round dumps, `testgrad` on raw and on wrapped copies of the same state differs by up to 36.7 kcal/mol/Å
when an atom is more than one box length out, and by 0.0003 otherwise.

**Fix.** `PLUMED-WRAPMOL` restores molecule-by-molecule wrapping while PLUMED is active. It is off by default so that
upstream behaviour is unchanged; with it, PLUMED collective variables must use the minimum-image convention, which is
PLUMED's default. All engine tests above (except E0) use it.

**B2, dynamics — pending.** Three 500 ps single-replica runs (job 2179857): A unmodified, no PLUMED; B unmodified,
one PLUMED restraint; C patched, same input plus `PLUMED-WRAPMOL`. Expected: B fails when the first molecule passes
one box length outside, A and C do not. Not yet analysed.

This needs no exchange to appear: any sufficiently long Tinker-HP GPU + PLUMED run of a liquid is exposed. A draft
report for the developers is in [UPSTREAM_BUG_REPORT_DRAFT.md](UPSTREAM_BUG_REPORT_DRAFT.md).

## 6. Limits and caveats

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

## 7. How the work was done

The patch, tests and documents were written by an AI coding agent (Claude Fable 5.2) in one working session on
2026-12-01, directed and reviewed by J. Pfaendtner, as part of building automated simulation workflows. The upstream
wrapping problem was identified by the agent while debugging the first failed test round. [PROGRESS.md](PROGRESS.md)
is the unedited sequence, including the mistakes.
