# Validation

Evidence that the patch does what [DESIGN.md](DESIGN.md) says, test by test. Every number is printed by a script in
`analysis/` from files in `results/raw`; [PROVENANCE.md](PROVENANCE.md) maps each one to its script and data.
State of 2026-12-01: all planned tests have run and pass.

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
| Does it sample the right distribution? | E4 | Yes: free energy within 0.33 kJ/mol of the unbiased answer over a 6.8 kJ/mol range; acceptance as predicted on all 7 pairs; 74 round trips |
| Does a restarted run continue correctly? | E4 | Yes: the second 250 ps segment is a restart and the combined run passes |
| Is the upstream wrapping problem real, and does the keyword fix it? | B1–B3 | Yes: unmodified code gives a 40.9 kcal/mol energy error for a periodic image; with PLUMED on, a molecule passes the limit at 64 ps and the run dies at 153 ps; with the keyword the same run completes 1 ns |

## Test system

Tinker-HP's bundled `watersmall` example: 216 AMOEBA water molecules, cubic box 18.643 Å, 298 K, RESPA 2 fs (1 fs in
E3), one NVIDIA L40S for all replicas. Collective variable: distance *d* between two tagged oxygens (atoms 1 and 13).
Eight replicas, harmonic restraints at 0.26, 0.30, …, 0.54 nm, κ = 2000 kJ/mol/nm². Water was chosen because it ships
with the code, every reader can run it, and the answer for E4 is known independently (the O–O radial distribution
function).

## Tests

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
(Tinker-HP stops a plain constant-energy run at a swap; see [DESIGN.md](DESIGN.md)). `results/tables/e3_energy.txt`, figure `results/raw/e3/e3_energy.png`:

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

### E4: sampling

Does exchange leave the sampled distribution unchanged? Three independent estimates of the potential of mean force
between two water oxygens, W(d) = −kT ln[P(d)/d²]:

- eight windows **with** exchange every 100 steps (two 250 ps segments, the second restarted from the first with
  a new exchange seed; first 20 ps discarded),
- the same eight windows **without** exchange (500 ps; first 20 ps discarded),
- −kT ln g_OO(r) from an **unbiased** run of the same box (869 ps, 1,737 frames, all O–O pairs; planned as 1 ns,
  cut short by a build job that replaced its binary).

`results/tables/e4_sampling.txt`, 6 of 6 checks pass. Thresholds (1 kJ/mol; 3.5 standard errors) were fixed before
the data were seen.

| Check | Number |
|---|---|
| Window means and widths of *d*, exchange vs none | largest \|z\| 2.91 over 16 comparisons |
| W(d), exchange vs no exchange | max difference 0.62 kJ/mol, RMS 0.30 (range of W: 6.8 kJ/mol; 30 bins, 0.25–0.55 nm) |
| W(d), exchange vs unbiased | max difference 0.33 kJ/mol, RMS 0.13 |
| W(d), no exchange vs unbiased | max difference 0.53 kJ/mol, RMS 0.20 |
| Acceptance per pair, observed / predicted from the no-exchange samples | 0.62/0.63, 0.46/0.46, 0.34/0.36, 0.43/0.41, 0.44/0.46, 0.41/0.42, 0.46/0.43; largest \|z\| 1.23 |
| Replica flow | 74 complete round trips of configurations through the ladder in 8,750 pair decisions; overall acceptance 0.450 |

![Free energy along the O–O distance](results/raw/e4/e4_pmf.png)

For water the windows already overlap well without exchange, so this test shows correctness, not a speed-up.

**Restart.** The first attempt at the second segment stopped at step 90, before any exchange, because all replicas
tried to back up the shared PLUMED log at the same moment (an upstream restart hazard, see DESIGN.md). With the old
log renamed first the segment ran to the end (job 2180918).

## Upstream problem: molecules are not wrapped when PLUMED is active

**Observation.** The first engine tests crashed, and so did the control *without* exchange, and so did eight replicas
on the unmodified binary.

**Cause.** `bounds.f90` wraps each molecule into the box every time the lists are rebuilt, except when PLUMED is
active: then it only shifts the whole system by its centre of mass, so that PLUMED sees unbroken trajectories.
Individual molecules then diffuse out of the box without limit. The GPU neighbour-list code assigns atoms to cells
with a single-image fold (`image_orth_inl`), which is correct only up to one box length outside. An atom further out
gets the wrong cell, and energy and forces are silently wrong.

**Fix.** `PLUMED-WRAPMOL` restores molecule-by-molecule wrapping while PLUMED is active. Off by default, so upstream
behaviour is unchanged; with it, PLUMED collective variables must use the minimum-image convention (PLUMED's
default). All engine tests above except E0 use it.

Results: `results/tables/bug.txt` (`analysis/a_bug.py`).

### B1: static proof with the unmodified binaries

No dynamics and no PLUMED keyword. One water of the bundled example structure is translated by whole box lengths.
All four structures are the same periodic configuration and must give the same energy and gradient
(unmodified `analyze` and `testgrad`):

| Shift of one water | Potential energy (kcal/mol) | Largest gradient change (kcal/mol/Å) | Atoms with gradient changed by > 0.01 |
|---|---|---|---|
| none | −1923.7494 | – | – |
| +1 box length | −1923.7494 | 0.0001 | 0 of 648 |
| +2 box lengths | −1964.6077 | 24.15 | 614 of 648 |
| −2 box lengths | −1964.6077 | 24.15 | 614 of 648 |

### B3: eight replicas with PLUMED restraints, no exchange

Same input as the E4 control (2 fs, 298 K). A replica counts as failed when its temperature leaves 150–600 K.

| Binary | `PLUMED-WRAPMOL` | Outcome |
|---|---|---|
| unmodified | not available | replica 6 blew up after 75 ps |
| patched | not set | replica 1 blew up after 92 ps |
| patched | set | all 8 replicas healthy for the full 500 ps |

The first two rows fail in the same way, so the failure does not come from the patch; the third shows the keyword
removes it.

### B2: single replica with trajectories

One replica, 2 fs, 298 K, 1 ns, frames every 1 ps (job 2180917). For every frame the largest |coordinate| of any
atom in units of the box length *L* (box centred on the origin); the single-image fold is valid below 1.5.

| Run | Binary | PLUMED | Largest \|x\|/L | First frame beyond 1.5 | Outcome |
|---|---|---|---|---|---|
| A | unmodified | none | 0.55 | never | completes 1 ns |
| B | unmodified | one distance restraint | 2.16 | 64 ps | fails at 153 ps |
| C | patched | same + `PLUMED-WRAPMOL` | 0.55 | never | completes 1 ns |

In run B the forces were wrong for about 90 ps before the run failed visibly: the damage is silent first.

A first attempt at these runs was invalid (a quoting error in the run script left the PLUMED line out of B and C)
and is not used.
