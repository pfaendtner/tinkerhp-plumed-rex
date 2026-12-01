# DRAFT — not filed. For review by J. Pfaendtner before anything is sent.

Intended place: an issue at <https://github.com/TinkerTools/tinker-hp/issues>, under J. Pfaendtner's name.
Items in [brackets] are open until the dynamics runs (B2) are analysed.

---

**Title:** GPU v1.3 + PLUMED: molecules are never wrapped, and forces become wrong once an atom is more than one box length outside the box

**Version:** `v1.3/GPU` at commit `505c87bd` (2026-11-04), preset `gpu-fpa-plumed-make`, NVHPC 26.1, CUDA 12.9,
NVIDIA L40S, bundled PLUMED 2.7.0-dev.

### Summary

1. When PLUMED is active, `bounds` does not wrap molecules into the box; it only translates the whole system by its
   centre of mass. In a liquid, molecules then diffuse arbitrarily far from the box.
2. The energy and forces of the GPU code are wrong for a structure in which an atom lies more than about one box
   length outside the box. This can be shown without PLUMED and without dynamics (below).

Together: any sufficiently long GPU + PLUMED simulation of a liquid silently gets wrong forces and eventually fails.
[In our hands a 216-water box with one PLUMED distance restraint fails after … ps; the same run without PLUMED does
not.]

### Minimal reproduction of (2): static, unmodified binaries, bundled example

Take `examples/watersmall.xyz` (216 waters, cubic box 18.643 Å). Make three copies in which the water formed by atoms
100–102 is translated along x by +1, +2 and −2 box lengths. These are the same periodic configuration.

```bash
for s in 0 1 2 -2; do
  awk -v s=$s -v L=18.643 'NR==1 {print; next} {x=$3; if ($1>=100 && $1<=102) x=$3+s*L;
       printf "%6d  %-2s %14.6f %14.6f %14.6f %5d", $1, $2, x, $4, $5, $6;
       for (k=7; k<=NF; k++) printf " %5d", $k; printf "\n"}' watersmall.xyz > w_s$s.xyz
  cp watersmall.key w_s$s.key
  mpirun -n 1 analyze w_s$s.xyz E | grep "Total Potential Energy"
done
```

| Shift | Total potential energy (kcal/mol) |
|---|---|
| 0 | −1923.7494 |
| +1 box length | −1923.7494 |
| +2 box lengths | −1964.6077 |
| −2 box lengths | −1964.6077 |

Expected: four identical energies. The analytic gradient (`testgrad`) is affected in the same way: for MD states with
an atom beyond one box length, the gradient of the raw structure and of the same structure wrapped into the box
differ by up to 36.7 kcal/mol/Å; they agree to 0.0003 kcal/mol/Å when no atom is that far out.

### Reproduction of (1) + (2) in dynamics [numbers to be filled in]

`watersmall`, RESPA 2 fs, NVT 298 K, 500 ps, one replica:

| Run | Binary | PLUMED | Result |
|---|---|---|---|
| A | unmodified | none | [completes] |
| B | unmodified | `d: DISTANCE ATOMS=1,13`, `RESTRAINT ARG=d AT=0.34 KAPPA=2000` | [fails at … ps, when the first molecule is … box lengths outside] |
| C | with the fix below | same as B | [completes] |

We also saw the failure with eight replicas (`REPLICAS 8`) on the unmodified binary.

### Probable cause

- `source/bounds.f90`: with `lplumed` true, the molecule loop is skipped and only the centre of mass of the whole
  system is brought back.
- The neighbour-list cell assignment folds coordinates with a single periodic image (`image_orth_inl`), which is
  correct only for atoms within one box length of the box. Without PLUMED the per-molecule wrap guarantees that;
  with PLUMED nothing does.

### Suggested fix

Either make the cell assignment robust to any coordinate (full fold), or wrap molecules also when PLUMED is active.
We use the second, behind a keyword so that the default is unchanged: a branch in `bounds` that wraps molecule by
molecule when `PLUMED-WRAPMOL` is in the key file. PLUMED's collective variables use the minimum-image convention by
default, so they are unaffected. The patch (about 20 lines for this part) is at
<https://github.com/pfaendtner/tinkerhp-plumed-rex> [repository is private until released] together with the tests.
With it, the same eight-replica runs that failed complete, and forces stored by the MD agree with `testgrad` on the
wrapped structure to 0.007 kcal/mol/Å over 48 tested states.

The same repository adds replica exchange between PLUMED biases (`GREX`) to the Tinker-HP PLUMED interface, with
tests; we would be glad to contribute it if it is of interest.

### How this was found

The problem was identified with the help of an AI coding agent (Anthropic's Claude Fable 5.2) while we were building
automated simulation workflows and debugging them with agentic AI: the agent's own replica-exchange tests failed, the
no-exchange control and the unmodified binary failed in the same way, and the static test above isolated the cause.
All results were reviewed by J. Pfaendtner; the full record is in the repository (`PROGRESS.md`, `PROVENANCE.md`).
