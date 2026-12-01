#!/usr/bin/env python3
"""Stage e2: are the forces stored after a swap the forces of the new configuration under the replica's own bias?

Usage: a_e2_forces.py <e2 dir> <e1 dir> <e3/fault1 dir>
For every post-swap dump (PLUMED-REX-DEBUG) the stored accelerations are converted back to a gradient,
    g_stored = -m (a + aalt) / convert          (RESPA: a = slow part incl. PLUMED, aalt = fast part)
and compared with an independent evaluation at the dumped positions:
    g_ref = analytic force-field gradient from the Tinker-HP testgrad program (no PLUMED)
            + gradient of the replica's own harmonic restraint, computed here from the positions.
Checks:
 1 e1 dumps (correct exchange): max |g_stored - g_ref| is at the level of single-precision force noise
 2 the PLUMED force used for the correction equals the analytic restraint force
 3 e3/fault1 dumps (PLUMED-REX-FAULT 1, partner's bias force kept): the same comparison fails by the size of the
   bias-force difference, on the two restrained atoms only, i.e. the test detects a missing correction"""
import sys, glob, os
import numpy as np
from rexio import *

e2, e1, f1 = sys.argv[1:4]; res = []; I, J = 0, 12                     # restrained atoms 1 and 13 (0-based)


def check(ok, name, detail):
    res.append(ok); print(("PASS " if ok else "FAIL ") + name + ": " + detail)


def one(dump, tg):
    L = xopen(dump).read().splitlines()
    n, att, step, rep, par = [int(x) for x in L[1].split()]
    A = np.array([[float(x) for x in l.split()] for l in L[3:3 + n]])
    x, a, aalt, fnew, fpar, m = A[:, 0:3], A[:, 6:9], A[:, 9:12], A[:, 12:15], A[:, 15:18], A[:, 18]
    g = np.array([[float(t) for t in l.split()[2:5]] for l in xopen(tg) if l.strip().startswith("Anlyt") and len(l.split()) == 6 and l.split()[1].isdigit()])
    assert g.shape == (n, 3), (tg, g.shape)
    dv = x[I] - x[J]; dv -= BOX * np.round(dv / BOX); d = np.linalg.norm(dv)          # A
    dvdr = KAPPA * (d / 10.0 - CENTRES[rep]) / KCAL / 10.0                           # dV/dd in kcal/mol/A
    fb = np.zeros((n, 3)); fb[I] = -dvdr * dv / d; fb[J] = +dvdr * dv / d            # analytic restraint force
    g_stored = -m[:, None] * (a + aalt) / CONVERT
    g_ref = g - fb
    dev = np.abs(g_stored - g_ref)
    return dict(rep=rep, par=par, att=att, dmax=dev.max(), imax=int(dev.max(axis=1).argmax()) + 1, drest=dev[[I, J]].max(),
                dother=np.delete(dev, [I, J], axis=0).max(), fplm=np.abs(fnew - fb).max(), dbias=np.abs(fnew - fpar).max(),
                gmax=np.abs(g).max(), grms=np.sqrt((g ** 2).mean()), d=d / 10.0)


rows = {}
for tag, src in (("e1", e1), ("fault1", f1)):
    rows[tag] = []
    for dump in sorted(x[:-3] if x.endswith(".gz") else x for x in glob.glob(f"{src}/w_reps00?_rexdump00?.txt*")):
        tg = f"{e2}/{os.path.basename(src.rstrip('/'))}_{os.path.basename(dump)[:-4]}.testgrad.log"
        if have(tg):
            rows[tag].append(one(dump, tg))
    print(f"--- {tag}: {len(rows[tag])} post-swap states  (kcal/mol/A)")
    print("rep<-partner attempt  d(nm)  max|g_stored-g_ref|  on restrained atoms  on other atoms  |F_bias,own-F_bias,partner|  |F_plumed-analytic|")
    for r in rows[tag]:
        print(f"  {r['rep']}<-{r['par']}      {r['att']:4d}   {r['d']:.3f}      {r['dmax']:10.5f}        {r['drest']:10.5f}       {r['dother']:10.5f}        {r['dbias']:10.4f}             {r['fplm']:.1e}")
a = rows["e1"]
if a:
    noise = max(r["dother"] for r in a)
    check(max(r["dmax"] for r in a) < 0.05, "1 stored forces = independent gradient + own restraint (correct exchange)",
          f"{len(a)} states: max deviation {max(r['dmax'] for r in a):.5f} kcal/mol/A (on the restrained atoms {max(r['drest'] for r in a):.5f}); "
          f"force scale: max {max(r['gmax'] for r in a):.1f}, rms {np.mean([r['grms'] for r in a]):.1f}; bias-force change at the swap up to {max(r['dbias'] for r in a):.2f}")
    check(max(r["fplm"] for r in a) < 1e-8, "2 PLUMED force used in the correction = analytic restraint force", f"max deviation {max(r['fplm'] for r in a):.1e} kcal/mol/A")
b = rows["fault1"]
if b:
    ok = all(abs(r["drest"] - r["dbias"]) < 0.05 and r["drest"] > 10 * r["dother"] for r in b if r["dbias"] > 0.2)
    check(ok and any(r["dbias"] > 0.2 for r in b), "3 negative control: a missing bias-force correction is detected",
          f"{len(b)} states: deviation on the restrained atoms {min(r['drest'] for r in b):.3f} to {max(r['drest'] for r in b):.3f} kcal/mol/A "
          f"= bias-force difference ({min(r['dbias'] for r in b):.3f} to {max(r['dbias'] for r in b):.3f}); other atoms {max(r['dother'] for r in b):.5f}")
print(f"RESULT {sum(res)}/{len(res)} checks passed")
sys.exit(0 if all(res) else 1)
