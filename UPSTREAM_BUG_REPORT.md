# Upstream report (filed 2026-12-02)

Filed by J. Pfaendtner as issue <https://github.com/TinkerTools/tinker-hp/issues/35>; the wrapping fix alone
(keyword `PLUMED-WRAPMOL`, three files) is proposed in <https://github.com/TinkerTools/tinker-hp/pull/36>.
The text below is the report as filed (without one sentence on internal review).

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
In our hands a 216-water box with a PLUMED distance restraint fails after 75 ps.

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

| Shift | Total potential energy (kcal/mol) | Largest change of the analytic gradient (kcal/mol/Å) | Atoms with gradient changed by > 0.01 |
|---|---|---|---|
| 0 | −1923.7494 | – | – |
| +1 box length | −1923.7494 | 0.0001 | 0 of 648 |
| +2 box lengths | −1964.6077 | 24.15 | 614 of 648 |
| −2 box lengths | −1964.6077 | 24.15 | 614 of 648 |

Expected: four identical energies and gradients (`analyze ... E` and `testgrad ... Y N N`).

### Reproduction of (1) + (2) in dynamics

`watersmall`, RESPA 2 fs, NVT 298 K, `REPLICAS 8`, each replica with one harmonic PLUMED restraint on the distance
between atoms 1 and 13 (`RESTRAINT ARG=d AT=@replicas:0.26,...,0.54 KAPPA=2000`), no exchange:

| Binary | Result |
|---|---|
| unmodified | one replica blows up after 75 ps (total energy +10⁵ kcal/mol) |
| with the fix below, keyword not set | one replica blows up after 92 ps |
| with the fix below, keyword set | all 8 replicas run the full 500 ps |

Single replica, same system, 1 ns, frames every 1 ps. "Largest |x|/L" is the largest coordinate of any atom in
units of the box length (box centred on the origin):

| Run | Binary | PLUMED | Largest \|x\|/L | First frame beyond 1.5 | Outcome |
|---|---|---|---|---|---|
| A | unmodified | none | 0.55 | never | completes 1 ns |
| B | unmodified | `d: DISTANCE ATOMS=1,13`, `RESTRAINT ARG=d AT=0.34 KAPPA=2000` | 2.16 | 64 ps | fails at 153 ps |
| C | with the fix below | same as B, plus the keyword | 0.55 | never | completes 1 ns |

In run B the run continued for about 90 ps after the first atom passed 1.5 box lengths, so wrong forces are silent
before they are fatal.

### Probable cause

- `source/bounds.f90`: with `lplumed` true, the molecule loop is skipped and only the centre of mass of the whole
  system is brought back. This is deliberate: the comment there reads "with PLUMED we don't know which atoms are in
  the cv so we wrap the whole system at once", i.e. molecules are left unwrapped so that collective variables never
  see a molecule jump. The choice is reasonable for the collective variables; the problem is what it does to the
  forces (next point).
- No PLUMED input option can change this. `NOPBC`, `WHOLEMOLECULES`, `PERIODIC=` and the like only control how PLUMED
  computes its variables from the coordinates it is given; the wrong energies and forces come from Tinker-HP's own
  non-bonded code and appear with no PLUMED input at all (static test above).
- The neighbour-list cell assignment folds coordinates with a single periodic image (`image_orth_inl`), which is
  correct only for atoms within one box length of the box. Without PLUMED the per-molecule wrap guarantees that;
  with PLUMED nothing does.

### Suggested fix

Either make the cell assignment robust to any coordinate (full fold), or wrap molecules also when PLUMED is active.
We use the second, behind a keyword so that the default is unchanged: a branch in `bounds` that wraps molecule by
molecule when `PLUMED-WRAPMOL` is in the key file. PLUMED's collective variables use the minimum-image convention by
default, so they are unaffected; inputs that switch it off (`NOPBC`) or that rely on unwrapped coordinates need
`WHOLEMOLECULES` or must keep the keyword off, which is why it is opt-in. The patch (about 20 lines for this part) is at
<https://github.com/pfaendtner/tinkerhp-plumed-rex> together with the tests.
With it, the eight-replica run that failed completes, and forces stored by the MD agree with `testgrad` on the
wrapped structure to 0.007 kcal/mol/Å over 48 tested states.

The same repository adds replica exchange between PLUMED biases (`GREX`) to the Tinker-HP PLUMED interface, with
tests; we would be glad to contribute it if it is of interest.

### How this was found

The problem was identified with the help of an AI coding agent (Anthropic's Claude Fable 5.2) while we were building
automated simulation workflows and debugging them with agentic AI: the agent's own replica-exchange tests failed, the
no-exchange control and the unmodified binary failed in the same way, and the static test above isolated the cause.
The full record is in the repository (`PROGRESS.md`, `PROVENANCE.md`).
