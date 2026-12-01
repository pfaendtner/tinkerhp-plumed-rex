# Provenance

Where every piece comes from and how every number in [VALIDATION.md](VALIDATION.md) is produced.


## Upstream source

| Item | Value |
|---|---|
| Code | Tinker-HP, <https://github.com/TinkerTools/tinker-hp>, directory `v1.3/GPU` |
| Commit | `505c87bda222caeb493c4e7c1a40964fcd2b69e7` (2026-11-04; head of the default branch on 2026-12-01) |
| PLUMED | 2.7.0-dev as bundled in `v1.3/GPU/plumed2`; `src/core/GREX.cpp` read for the call sequence and sign convention |
| Licence | Tinker-HP licence (redistribution not allowed): nothing of it is in this repository |

Git blob hashes of the four files the patch changes, as found in our copy and checked against GitHub at that commit:

| File (`v1.3/GPU/source/`) | Blob hash (first 8) |
|---|---|
| `MOD_plumed.f90` | `3bac1209` |
| `plumed.f90` | `95a4a27d` |
| `dynamic.f90` | `6a097b2c` |
| `bounds.f90` | `09f50dc4` |

Check your copy with `git hash-object v1.3/GPU/source/<file>` before patching.

## What we ship

| File | SHA-256 (2026-12-01) |
|---|---|
| `patch/tinker-hp-1.3-gpu-plumed-rex.patch` | `f3502e4d98478ec64156aa181b472e69a5074dbe616d809c5417b497996e4f5c` |
| `src/plumed_rex_core.inc.f90` | `1afd872df8b816cabd10e1ff627e81248b8bbc86e6fd56c9441c36e07c42b6d6` |

The patch is `diff -U1 -r` (one context line, 32 upstream context lines in total, the minimum `patch` needs to place
the hunks). It was verified to apply to the pristine files and to reproduce our modified files exactly.

Not shipped, although the test runs used them: Tinker-HP's `examples/watersmall.xyz`, `examples/watersmall.key`,
`params/water.prm`. `tests/engine/engine_tests.sh common` copies them from your Tinker-HP tree. The key files of the
runs (the upstream example key plus the lines the script adds) were removed from `results/raw` for the same reason;
the added lines are in `engine_tests.sh`.

## Software

| Component | Version |
|---|---|
| Compiler, MPI, CUDA | NVHPC 26.1 with HPC-X (Open MPI), CUDA 12.9 (module `nvhpc-hpcx-cuda12/26.1`) |
| CMake | 4.1.1; Tinker-HP preset `gpu-fpa-plumed-make` (fixed-precision arithmetic, double-precision dynamics) |
| GPU | NVIDIA L40S (NC State Hazel cluster, Slurm) |
| Unit tests | gfortran 16.2 (Homebrew, macOS), Python 3 + pytest |
| Analysis | Python 3, numpy; matplotlib for the figure |
| SHA-256 of `dynamic_plm.fpa` as built | patched `8efca62e1e8250d062310e4b0fa1e6c3e616efffec226355df57e17f76979bd5`; unpatched `aadf26a1f22eeb5026e2f4ddfa5373ed4d58878d40e0f41240359171411c6dfd` |

## Cluster jobs

| Job | What | Outcome |
|---|---|---|
| 2179290 | build, first version of the patch | cancelled after 3 min to add log columns and the fault switch |
| 2179292 | build, second version | built |
| 2179296 | engine tests, first round | E0, E1m passed; E1 crashed, E3 stopped at the first swap (see PROGRESS.md) |
| 2179297 | E4 with exchange on that build | cancelled before use |
| 2179298 | E4 without exchange on that build | crashed: first evidence that the problem is not in the exchange |
| 2179778 | 8 replicas, unmodified binary, no exchange | crashed |
| 2179607 | build, final version (wrapping keyword added) | built; binaries used for everything below |
| 2179608 | engine tests `prep e0 e1 e1m e3 e2`, final build | all pass → `results/raw` |
| 2179609 | E4 with exchange | segment 1 (250 ps) complete; segment 2 stopped at step 90 on a PLUMED log backup race (not an exchange fault) |
| 2179610 | E4 without exchange, `PLUMED-WRAPMOL` | complete, 500 ps |
| 2179299 | unbiased run for g(r), no PLUMED (binary of build 2179292) | ended with a bus error at 869 ps of 1 ns when build 2179607 replaced the binary it was running; the 1,737 frames written until then are used |
| 2179611 | patched binary without `PLUMED-WRAPMOL`, 8 replicas | replica 1 blew up at 92 ps |
| 2179778 | unmodified binary, 8 replicas | replica 6 blew up at 75 ps |
| 2179857 | upstream bug: static shift test (B1); runs A, B, C | B1 valid; runs B, C invalid (script error left PLUMED out), not used |
| 2180917 | rerun of A, B, C (B2), 1 ns | A and C complete; B fails at 153 ps → `results/raw/bug_dyn` |
| 2180918 | E4 exchange segment 2 (restart) | complete, 250 ps |

## Script → data → number

| VALIDATION.md item | Script and arguments (from `analysis/`) | Input | Saved output |
|---|---|---|---|
| U1–U6 | `python -m pytest -q tests/unit` | `tests/unit/test_rex_core.f90`, `src/plumed_rex_core.inc.f90` | `tests/unit/unit_test_output.txt` |
| E0 table | `a_e0_inert.py ../results/raw/e0` | `e0/{ref1,ref2,new}/COLVAR`, `out.log.gz` | `results/tables/e0_inert.txt` |
| E1 table, acceptance | `a_e1_bookkeeping.py ../results/raw/e1 20261201` | `e1/w_reps00N_rex.log`, `COLVAR.N` | `results/tables/e1_bookkeeping.txt` |
| E1m | `a_e1_bookkeeping.py ../results/raw/e1m 20261202 --metad` | `e1m/…` | `results/tables/e1m_bookkeeping_metad.txt` |
| E2 table, F1 | `a_e2_forces.py ../results/raw/e2 ../results/raw/e1 ../results/raw/e3/fault1` | `…_rexdump00M.txt.gz`, `e2/*.testgrad.log.gz` | `results/tables/e2_forces.txt` |
| E3 table, figure, F2 | `a_e3_energy.py ../results/raw/e3` | `e3/{ctl,rex,fault1,fault2}/out_N.log.gz`, `COLVAR.N.gz`, rex logs | `results/tables/e3_energy.txt`, `results/raw/e3/e3_energy.{tsv,png}` |
| E4 tables | `a_e4_sampling.py ../results/raw/e4` | `e4/rex/COLVAR_seg{1,2}.N.gz`, rex logs; `e4/ctl/COLVAR.N.gz`; `e4/gr/w.arc.gz` | `results/tables/e4_sampling.txt`, `results/raw/e4/e4_pmf.{tsv,png}` |
| B1, B3 | `a_bug.py ../results/raw` | `bug_shift/*.analyze.log`, `*.testgrad.log.gz`; `ubug_stock/`, `ubug_patched_nowrap/`, `e4/ctl/` `out_N.log.gz` | `results/tables/bug.txt` |
| B2 | `a_bug.py ../results/raw` | `bug_dyn/{A,B,C}/out.log.gz`, `w.arc.gz` | `results/tables/bug.txt` |

Raw files larger than about 1 MB are stored gzip-compressed; the readers in `analysis/rexio.py` open either form.
`results/raw_v0_first_round.tar.gz` is the first test round on the build without the wrapping keyword, kept as the
record of the failures described in PROGRESS.md; no number in VALIDATION.md depends on it.

## Regenerating the raw data

```bash
export REX_BIN=<patched build>/bin REF_BIN=<unpatched build>/bin THP_GPU=<tinker-hp>/v1.3/GPU WORK=$PWD/work
bash tests/engine/engine_tests.sh common prep e0 e1 e1m e3 e2      # ~25 min on one L40S
bash tests/engine/engine_tests.sh e4rex e4ctl e4gr                 # ~1 h each
STOCK_BIN=$REF_BIN bash tests/engine/upstream_bug.sh shift run
```

`LAUNCH` (default `srun --mpi=pmix`) and `OUTFLAG` adapt the script to another MPI launcher.

## Authorship and AI use

- Direction, requirements, review and responsibility: Jim Pfaendtner.
- Reading of the Tinker-HP and PLUMED sources, design, patch, tests, analysis scripts, cluster job submission and
  these documents: Claude Fable 5.2 (model id `claude-fable-5-2`, Anthropic) running in Claude Code as a coding
  agent, in one session on 2026-12-01. Commits carry a `Co-Authored-By: Claude Fable 5.2` trailer.
- The upstream wrapping problem (VALIDATION.md, "Upstream problem") was identified by the agent while debugging failed tests of
  its own patch, during work on automated simulation workflows.
- No number in these documents was typed from memory; each is printed by a script from raw data. The one time this
  rule was broken (a reference random number) is recorded in PROGRESS.md.

## Redaction

In the `plumed.log` files under `results/raw` and inside `results/raw_v0_first_round.tar.gz`, the cluster user name was replaced by `<user>`. Nothing else in the raw files was edited.
