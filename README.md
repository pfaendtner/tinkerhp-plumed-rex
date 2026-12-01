# tinkerhp-plumed-rex

Replica exchange between PLUMED biases for **Tinker-HP 1.3 (GPU)**, as a patch, with the tests that show it works.

Tinker-HP can run several replicas in one MPI job (`REPLICAS n`) and hands PLUMED the inter-replica communicator, but
upstream never attempts an exchange. This patch adds the exchange (bias exchange / Hamiltonian replica exchange in the
sense of the PLUMED–GROMACS interface: replica *i* keeps bias *i*, configurations swap), and a fix for an upstream
problem found on the way: with PLUMED active, Tinker-HP stops wrapping molecules into the box, and its neighbour lists
give wrong forces once a molecule has drifted more than about one box length out.

> **Status: 2026-12-01, version 0.1.0, private, not yet released.** Unit tests and all engine tests run so far pass:
> inertness, bookkeeping, forces, energy balance, two negative controls, and sampling on the first 250 ps segment.
> Two runs are still open (a restarted exchange segment and single-replica reproductions of the upstream problem);
> see the summary table in [VALIDATION.md](VALIDATION.md).

| Document | What it holds |
|---|---|
| [DESIGN.md](DESIGN.md) | What was missing upstream, how the exchange is implemented, limits and caveats |
| [VALIDATION.md](VALIDATION.md) | The tests and their results, one by one, including the upstream wrapping problem |
| [PROVENANCE.md](PROVENANCE.md) | Upstream commit and file hashes, toolchain, job numbers, script → data → number tables, authorship |
| [PROGRESS.md](PROGRESS.md) | Chronological development log, including dead ends |
| [RESOURCES.md](RESOURCES.md) | Compute and AI-agent cost |
| [UPSTREAM_BUG_REPORT_DRAFT.md](UPSTREAM_BUG_REPORT_DRAFT.md) | Draft report of the wrapping problem for the Tinker-HP developers (not filed) |

## What this repository contains, and what it does not

Tinker-HP is distributed under its own licence, which does not allow redistribution. This repository therefore holds
**only** our own work: a unified diff with one line of context, one new include file, tests and analysis scripts.
It contains no Tinker-HP source file, parameter file, example input or binary. You need your own licensed copy of
Tinker-HP (<https://github.com/TinkerTools/tinker-hp>).

## Install

```bash
git clone https://github.com/TinkerTools/tinker-hp.git
cd tinker-hp && git checkout 505c87bda222caeb493c4e7c1a40964fcd2b69e7
patch -p1 < /path/to/tinkerhp-plumed-rex/patch/tinker-hp-1.3-gpu-plumed-rex.patch
cp /path/to/tinkerhp-plumed-rex/src/plumed_rex_core.inc.f90 v1.3/GPU/source/
```

Then build the GPU version with PLUMED as usual (double precision or fixed precision `fpa`; the mixed/single
precision build is refused at run time). The patch touches four files in `v1.3/GPU/source`: `MOD_plumed.f90`,
`plumed.f90`, `dynamic.f90`, `bounds.f90`.

## Use

In the key file, next to `REPLICAS n` and `PLUMED <input> <log>`:

| Keyword | Meaning |
|---|---|
| `PLUMED-REX n` | attempt exchanges between neighbouring replicas every *n* MD steps |
| `PLUMED-REX-SEED s` | seed of the exchange random stream (default 12345); change it for every restarted segment |
| `PLUMED-REX-TEMP T` | temperature in the Metropolis criterion (default: the thermostat temperature) |
| `PLUMED-REX-DEBUG m` | write the full state after the first *m* swaps of each replica (for the force test) |
| `PLUMED-WRAPMOL` | wrap molecule by molecule while PLUMED is active. **Recommended for every Tinker-HP + PLUMED run**, with or without exchange; PLUMED collective variables must then be periodic-aware (PLUMED's default) |

Run with one MPI process per replica. In the PLUMED input give each replica its own bias with `@replicas:`, e.g.
`RESTRAINT ARG=d AT=@replicas:0.26,0.30,0.34 KAPPA=2000`. Output of replica *i* (`COLVAR.i`, `<name>_repsNNN.arc`)
stays "window *i*", so ordinary umbrella/WHAM/MBAR analysis works unchanged. Every decision is logged in
`<name>_repsNNN_rex.log`.

The patch stops with a message instead of running where the scheme is not valid or not tested: more than one MPI
process per replica, no thermostat, constant pressure, RATTLE, integrators other than VERLET, RESPA, BAOAB, BAOABRESPA.
**Only RESPA has been tested.**

## Reproduce

```bash
# unit tests: gfortran and pytest, no Tinker-HP needed (about 5 s)
python -m pytest -q tests/unit

# every number in VALIDATION.md from the raw logs in results/raw (numpy; matplotlib for the figure)
cd analysis
python a_e0_inert.py ../results/raw/e0
python a_e1_bookkeeping.py ../results/raw/e1 20261201
python a_e1_bookkeeping.py ../results/raw/e1m 20261202 --metad
python a_e2_forces.py ../results/raw/e2 ../results/raw/e1 ../results/raw/e3/fault1
python a_e3_energy.py ../results/raw/e3
python a_e4_sampling.py ../results/raw/e4
python a_bug.py ../results/raw
```

To regenerate the raw data you need the patched and the unpatched binaries and one GPU:
`tests/engine/engine_tests.sh` (stages `common prep e0 e1 e1m e3 e2`, about 25 min on one NVIDIA L40S) and
`tests/engine/upstream_bug.sh`; `hazel/*.sbatch` are the Slurm wrappers that were used. The GPU code is not
bit-reproducible, so a rerun gives statistically equivalent, not identical, trajectories; every check is written to
hold for any run.

## Layout

```
patch/      the diff against Tinker-HP 505c87bd
src/        plumed_rex_core.inc.f90: random numbers, pairing, Metropolis rule (shared by Tinker-HP and the unit tests)
tests/unit/     stand-alone Fortran tests + pytest driver
tests/engine/   test runs on Tinker-HP's bundled 216-water example
analysis/   one script per engine test; each prints PASS/FAIL lines with the numbers
results/    raw logs (bulky ones gzip-compressed), tables = saved output of the analysis scripts
hazel/      Slurm scripts as run on the NC State Hazel cluster
```

## Cite

This repository (see `CITATION.cff`), Tinker-HP (Lagardère et al., *Chem. Sci.* 2018; Adjoua et al., *JCTC* 2021) and
PLUMED (Tribello et al., *Comput. Phys. Commun.* 2014).

## License

Our files: MIT (see [LICENSE](LICENSE)). The patch is a derivative of Tinker-HP source and can only be used with a
licensed copy of Tinker-HP under the terms of the Tinker-HP licence.
