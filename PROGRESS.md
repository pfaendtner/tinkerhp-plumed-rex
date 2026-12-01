# Progress log

Chronological record of how the patch was written and tested, including dead ends.
Times are local (US Eastern) on 2026-12-01 unless noted. "Decision" marks a design choice;
"Finding" marks something learned about Tinker-HP or PLUMED.

---

## Session 1 — 2026-12-01

### ~04:00 Request and scope
- Request (J. Pfaendtner): add working replica exchange to Tinker-HP's PLUMED interface, prove that it works with
  standard tests, and publish the patch with full provenance before it is used for production (AMOEBA Nd³⁺–peptide
  binding ladders, which need bias exchange between umbrella windows).
- Starting point, established on 2026-11-20/30 in the parent project: Tinker-HP 1.3 GPU (GitHub commit `505c87bd`) runs
  several replicas in one MPI job (`REPLICAS n`) and hands PLUMED the inter-replica communicator (`GREX init`), but never
  calls an exchange. Replicas therefore never swap.

### 04:10 Reading the source
- **Finding:** `source/plumed.f90` calls only `GREX setMPIFIntercomm` and `GREX init`. No `GREX savePositions`,
  `setPartner`, `calculate`, `shareAllDeltaBias` or `getDeltaBias`, and no code that moves coordinates between replicas.
- **Finding:** the MD loop in `source/dynamic.f90` calls one integrator routine per step; a call after it is a clean
  hook. All replicas of a `REPLICAS` run share one key file; each replica is one "domain" with its own files
  (`<name>_repsNNN.dyn`, `.arc`), and PLUMED resolves `@replicas:` and per-replica file suffixes.
- **Finding:** Tinker-HP's own restart state is box, positions, velocities and the two acceleration arrays `a` (slow)
  and `aalt` (fast): that is what `mdsave` writes and `mdinitreps` reads. After reading it, `mdinitreps` runs
  `ddpme3d, reinitnl(0), reassignpme(.true.), mechanicstep(0), allocstep, nblist(0)`.
- **Finding:** in VERLET, RESPA, BAOAB and BAOABRESPA the PLUMED force enters through `gradient` (RESPA: only the slow
  part, `gradfast` switches PLUMED off) and therefore sits in `a`. `eplumed` leaves the force PLUMED returned in
  `pl_force`.
- **Finding:** each replica seeds its thermostat random numbers with `seed + rank`, so replicas are independent.
- **Finding:** the bundled PLUMED is 2.7.0-dev; `GREX.cpp` was read to fix the call sequence and the sign convention
  (`localDeltaBias = V_own(x_partner) − V_own(x_own)`, returned in MD energy units).

### 04:50 Design
- **Decision:** exchange configurations, not Hamiltonians, exactly as the PLUMED patches for GROMACS do. Replica *i*
  keeps bias *i*, so `COLVAR.i` and the trajectory of replica *i* stay "window *i*" and existing umbrella analysis
  works unchanged.
- **Decision:** an exchange is an in-memory restart from the partner's restart state (positions, velocities, `a`,
  `aalt`), followed by the same list rebuild sequence as `mdinitreps`.
- **Decision:** the partner's `a` contains the partner's bias force. It is removed (the partner sends its `pl_force`)
  and this replica's bias force at the new positions is added. That force comes from PLUMED itself
  (`prepareCalc` + `performCalcNoUpdate` at the same PLUMED step: forces only, no hills, no output), so no second
  force-field evaluation is needed and the next step starts from consistent forces.
- **Decision:** all replicas take the same decisions without extra communication: PLUMED shares all bias differences
  (`shareAllDeltaBias`) and every replica runs the same random stream (MRG32k3a, same seed, one number per pair).
- **Decision:** refuse to run where the scheme is not valid or not tested: more than one MPI process per replica,
  constant pressure (boxes would differ), RATTLE, integrators other than VERLET/RESPA/BAOAB/BAOABRESPA.
- **Decision:** the engine-independent logic (random numbers, pairing, Metropolis rule) lives in one include file
  that is compiled both into Tinker-HP and into the stand-alone unit tests.
- **Decision:** the induced-dipole predictor history belongs to the old positions and is cleared after a swap.

### 05:15 Code and unit tests
- `src/plumed_rex_core.inc.f90`, `tests/unit/test_rex_core.f90`, `tests/unit/test_unit.py` written.
- **Dead end / correction:** the first unit test compared the first random number with a value I had typed from
  memory (0.1270111501). The generator returned 0.1270111220. The memory was wrong, not the code: an independent
  implementation with exact Python integers gives 0.12701112204657714. The test now compares 20 numbers with that
  independent implementation and no number is taken from memory.
- 6 Fortran tests and 3 pytest tests pass (gfortran 16.2, macOS).
- The three Tinker-HP files to patch were checked against GitHub: their git blob hashes equal those of
  `TinkerTools/tinker-hp` at `505c87bda222caeb493c4e7c1a40964fcd2b69e7` (2026-11-04).

### 05:40 Build on the cluster
- Build job 2179290 (first version of the patch) started compiling; cancelled after 3 min to add two things to the
  log before any test ran: the PLUMED step number in every record, and a test-only switch `PLUMED-REX-FAULT` that
  makes the exchange deliberately wrong (1: partner's bias force kept; 2: neighbour lists not rebuilt) so that the
  tests can be shown to detect a broken exchange.
- Build job 2179292: source tar unpacked on node-local disk, patch applied, existing build directory relocated.
- Build job 2179292 finished; binaries in `thp_rex/bin`.

### ~06:00 First engine test round (job 2179296): two failures
- **E1 crashed** (one replica blew up after a few thousand steps) and **E3 stopped at the
  first accepted swap**.
- **Finding (E3):** Tinker-HP ends a constant-energy run when the total energy of a replica changes abruptly
  (`mdstat.f90`, "brutal shift in Total Energy"). A swap legitimately changes a replica's energy.
  **Decision:** the patch requires a thermostat and says so; the energy test runs with a thermostat coupling time of
  10⁹ ps, which leaves the dynamics constant-energy for the purpose of the test.
- **Dead end:** I first suspected the swap itself for the E1 crash and checked the dumped post-swap states with
  `testgrad`. Stored and reference forces disagreed by tens of kcal/mol/Å in some states and agreed to 0.004 in
  others. The pattern was not "swapped vs not" but "an atom far outside the box vs not".
- The no-exchange control on the same build (job 2179298) crashed as well, around step 3,900 after the 50 ps
  preparation. So did eight replicas on the **unmodified** binary (job 2179778). The exchange was not the cause.

### ~06:20 The cause: no molecule wrapping while PLUMED is active
- **Finding:** `bounds.f90` wraps molecule by molecule only when PLUMED is off. With PLUMED on it shifts the whole
  system by its centre of mass, so molecules leave the box and keep going. The GPU neighbour-list cell assignment
  folds coordinates with one periodic image (`image_orth_inl`), so an atom more than about one box length outside is
  put in the wrong cell and forces are wrong without any message.
- Check on the dumps: `testgrad` on the raw and on a re-wrapped copy of the same state differ by up to
  36.7 kcal/mol/Å when an atom is beyond one box length and by 0.0003 otherwise; the forces stored by the MD agree
  with the wrapped `testgrad` to 0.004.
- No issue about this in the Tinker-HP tracker (three issues mention PLUMED, none this).
- **Decision:** new keyword `PLUMED-WRAPMOL` (off by default: upstream behaviour unchanged) that wraps molecule by
  molecule while PLUMED is active. First name `PLUMED-WRAP-MOLECULES` was longer than Tinker's 20-character keyword
  buffer; renamed.
- **Decision:** dumps are wrapped (`tests/engine/wrap_dump.py`) before `testgrad`.
- Build job 2179607 with the keyword.

### ~06:45 Second round (job 2179608): all short tests pass
- E0 1/1, E1 9/9, E1m 7/7, E2 3/3, E3 3/3 (numbers in VALIDATION.md).
- Corrections to the analysis scripts made while reading real output, none of which changed a criterion after seeing
  whether it passed: the `testgrad` parser also matched header lines; E0 originally demanded bit-identical
  trajectories, which the GPU code does not give even for two runs of the same binary, and now compares against the
  spread of two unpatched runs; E3 uses 200-step block means because single-step values are noisy; the COLVAR reader tolerates the truncated last line of a run that was killed.
- **Finding:** the stale-bias-force fault (F1) cannot be seen in the energy balance (it acts for half a step); only the
  force test sees it. The stale-neighbour-list fault (F2) destroys the run within 1,719 steps.

### ~06:55 Upstream bug, static proof (job 2179857)
- Unmodified `analyze`: the example structure and the same structure with one water moved by +1 box length give
  −1923.7494 kcal/mol; moved by +2 or −2 box lengths, −1964.6077. Periodic images must have the same energy.
- Dynamics runs A/B/C and the E4 sampling runs (2179609–2179611) submitted.

### 07:59 Cluster connection lost
- The jobs had left the queue (2179857 06:58, 2179609 07:43, 2179610 07:59) but their output is on the cluster.
- Written meanwhile from the data already copied: README, the write-up, PROVENANCE, RESOURCES, the draft upstream
  report. Raw logs over ~1 MB gzip-compressed; readers accept both forms; all five analyses re-run and pass.
- **Decision:** key and structure files derived from Tinker-HP's example were taken out of `results/` so that the
  repository holds nothing from the Tinker-HP distribution.
- Open: E4 analysis, B2 analysis, binary checksums, job accounting.

### ~08:15 Cluster connection back; two faults in my own test scripts
- **Correction:** job 2179610 (E4 without exchange) had not finished at 07:59; the watcher reported it gone because
  the connection dropped during the query. The watcher now distinguishes "no reply" from "not in the queue".
- **Dead end (B2):** runs B and C of `upstream_bug.sh` had run **without PLUMED**. The script's `key` function called
  `shift` before writing the extra lines, so they went into a file named after the first keyword instead of the key
  file. The three runs were therefore identical and proved nothing. Found from a stray file name in the listing.
  Fixed; rerun as job 2180917 with 1 ns per run. The static test (B1) does not use extra key lines and is unaffected.
- **Finding (restart):** the second E4 exchange segment stopped at step 90, before any exchange. All replicas share
  one PLUMED log; when it already exists each replica tries to rename it to a backup at the same moment and PLUMED
  aborts ("renaming plumed.log into bck.1.plumed.log failed"). Upstream behaviour for any restarted `REPLICAS` run
  with PLUMED. The test now renames the old log first; rerun as job 2180918.
- B1 extended with gradients: 24.15 kcal/mol/Å error on 614 of 648 atoms for a water two box lengths away.
- B3: unmodified binary fails at 75 ps, patched without the keyword at 92 ps, patched with the keyword runs 500 ps.
- **Dead end (E4 analysis):** the first analysis of segment 1 failed two free-energy checks. Cause: the script
  converted COLVAR row numbers to time as if every step were printed, so it discarded 200 ps instead of 20 ps and
  kept only 50 ps of the exchange run. With the stride applied all six checks pass. Thresholds were not changed.

### ~08:30 Documents restructured
- The single write-up modelled on a paper was replaced by software documentation: `DESIGN.md` (implementation,
  limits) and `VALIDATION.md` (tests and results). Request of J. Pfaendtner.
- **Finding:** the unbiased g(r) run (job 2179299) stopped at 869 ps with a bus error at 06:07, the moment build job
  2179607 overwrote the binary it was executing. The frames written before that are unaffected and are used.
  Lesson: build into a new directory, never over binaries that running jobs use.

### ~09:10 Last two runs in
- B2 (job 2180917): unmodified without PLUMED and patched with `PLUMED-WRAPMOL` complete 1 ns with no atom beyond
  0.55 box lengths; unmodified with PLUMED has an atom beyond 1.5 box lengths from 64 ps and fails at 153 ps.
- E4 segment 2 (job 2180918) complete. Full 500 ps: 6 of 6 checks pass (exchange vs unbiased: 0.33 kJ/mol).
- The analysis did not find the gzip-compressed COLVAR files at first (file listing by suffix); fixed.
- Open: token count in RESOURCES.md; integrators other than RESPA untested.
