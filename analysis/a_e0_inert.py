#!/usr/bin/env python3
"""Stage e0: without the new keywords the patched binary must behave like the unpatched one.

Usage: a_e0_inert.py <e0 dir>     (expects ref1/ ref2/ new/: 500 steps from the same structure and seed, PLUMED restraint on)
ref1 and ref2 are two runs of the unpatched binary (their difference is the run-to-run reproducibility of the GPU code);
new is the patched binary. Compared: the restrained distance at every step (COLVAR) and the energies printed every step."""
import sys
import numpy as np
from rexio import *

d = sys.argv[1]; res = []
c = {k: read_colvar(f"{d}/{k}/COLVAR") for k in ("ref1", "ref2", "new")}
e = {k: step_energies(f"{d}/{k}/out.log") for k in ("ref1", "ref2", "new")}
n = min(len(v) for v in c.values()); m = min(len(v) for v in e.values())
print(f"{n} COLVAR rows, {m} energy rows per run. The GPU code is not bit-reproducible, so two identical runs separate chaotically;")
print("the patched run must separate from an unpatched run no faster than two unpatched runs separate from each other.")
print("first N steps   max |d_ref1 - d_ref2| (nm)   max |d_new - d_ref1| (nm)   max |E_ref1 - E_ref2|   max |E_new - E_ref1| (kcal/mol)")
ok = True
for k in (1, 10, 50, 100, 200, 500):
    a, b = np.abs(c["ref1"][:k, 1] - c["ref2"][:k, 1]).max(), np.abs(c["new"][:k, 1] - c["ref1"][:k, 1]).max()
    ea, eb = np.abs(e["ref1"][:k, 1:4] - e["ref2"][:k, 1:4]).max(), np.abs(e["new"][:k, 1:4] - e["ref1"][:k, 1:4]).max()
    print(f"   {k:4d}              {a:.2e}                   {b:.2e}                 {ea:.1e}                {eb:.1e}")
    if k <= 200:
        ok = ok and b <= 5 * a + 1e-9 and eb <= 5 * ea + 2e-4
ok = ok and np.array_equal(c["new"][0], c["ref1"][0])
print(("PASS " if ok else "FAIL ") + "without the new keywords the patched binary follows the unpatched one: identical first step, and over 200 steps the "
      "difference stays at the run-to-run level of the unpatched binary")
print(f"RESULT {int(ok)}/1 checks passed"); sys.exit(0 if ok else 1)
