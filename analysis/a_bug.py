#!/usr/bin/env python3
"""Upstream wrapping problem: static test (B1), 8-replica runs without wrapping (B3), single-replica runs A/B/C (B2).

Usage: a_bug.py <results/raw>      reads bug_shift/, ubug_stock/, ubug_patched_nowrap/, e4/ctl/ and bug_dyn/{A,B,C}/
B1  energy and analytic gradient of the example structure with one water moved by 0, +1, +2, -2 box lengths
    (unmodified analyze and testgrad). Periodic images: all must agree.
B3  8 replicas, PLUMED restraints, no exchange, 200 ps: unmodified binary and patched binary without PLUMED-WRAPMOL,
    against the patched binary with PLUMED-WRAPMOL (the E4 control run). A replica "failed" when its temperature
    leaves 150-600 K.
B2  one replica, frames every 1 ps: A unmodified without PLUMED, B unmodified with one PLUMED restraint, C patched with
    PLUMED-WRAPMOL. For every frame the largest |coordinate| in box lengths (box centred on the origin; the single-image
    fold of the neighbour-list code is valid below 1.5)."""
import sys, os, re
import numpy as np
from rexio import *

base = sys.argv[1]; res = []


def check(ok, name, detail):
    res.append(ok); print(("PASS " if ok else "FAIL ") + name + ": " + detail)


def grad(path):
    return np.array([[float(t) for t in l.split()[2:5]] for l in xopen(path) if l.strip().startswith("Anlyt") and len(l.split()) == 6 and l.split()[1].isdigit()])


# ---- B1
d = f"{base}/bug_shift"
if have(f"{d}/w_s0.analyze.log"):
    print("--- B1 static test, unmodified binaries\nshift (box lengths)   E_pot (kcal/mol)   max |g - g(shift 0)| (kcal/mol/A)   atoms with |dg| > 0.01")
    E, G = {}, {}
    for s in ("0", "1", "2", "-2"):
        E[s] = [float(l.split()[4]) for l in xopen(f"{d}/w_s{s}.analyze.log") if "Total Potential Energy" in l][0]; G[s] = grad(f"{d}/w_s{s}.testgrad.log")
    for s in E:
        dg = np.abs(G[s] - G["0"]).max(axis=1)
        print(f"   {s:>3}                 {E[s]:12.4f}          {dg.max():10.4f}                         {int((dg > 0.01).sum())} of {len(dg)}")
    check(abs(E["1"] - E["0"]) < 1e-3 and abs(E["2"] - E["0"]) > 1 and abs(E["-2"] - E["0"]) > 1, "B1 the unmodified code gives a different energy for a periodic image two box lengths away",
          f"E(+1) - E(0) = {E['1'] - E['0']:+.4f}, E(+2) - E(0) = {E['2'] - E['0']:+.4f}, E(-2) - E(0) = {E['-2'] - E['0']:+.4f} kcal/mol")


# ---- B3
def replica_end(path):
    """(last healthy step, last step, failed) from a verbose dynamic log."""
    e = step_energies(path)
    if len(e) == 0:
        return 0, 0, True
    bad = np.where((e[:, 4] < 150) | (e[:, 4] > 600))[0]
    return (int(e[bad[0] - 1, 0]) if len(bad) and bad[0] > 0 else int(e[-1, 0])), int(e[-1, 0]), len(bad) > 0


print("--- B3 eight replicas with PLUMED restraints, no exchange (2 fs steps)")
for lab, dd, want_fail in (("unmodified binary", "ubug_stock", True), ("patched, no PLUMED-WRAPMOL", "ubug_patched_nowrap", True), ("patched, PLUMED-WRAPMOL", "e4/ctl", False)):
    if not have(f"{base}/{dd}/out_0.log"):
        print(f"{lab}: no data"); continue
    ends = [replica_end(f"{base}/{dd}/out_{i}.log") for i in range(8)]
    failed = [i for i, x in enumerate(ends) if x[2]]; last = max(x[1] for x in ends)
    msg = (f"replica {failed[0]} blew up after step {ends[failed[0]][0]} ({ends[failed[0]][0] * 0.002:.0f} ps); run ended at step {last}" if failed else f"all 8 replicas healthy to step {last} ({last * 0.002:.0f} ps)")
    check(bool(failed) == want_fail, f"B3 {lab}", msg)


# ---- B2
def excursions(path):
    """per frame: max |coordinate| / L."""
    out = []; fh = xopen(path)
    while True:
        head = fh.readline()
        if not head.strip():
            break
        n = int(head.split()[0]); L = float(fh.readline().split()[0])
        xyz = np.array([[float(t) for t in fh.readline().split()[2:5]] for _ in range(n)])
        out.append(np.abs(xyz).max() / L)
    return np.array(out)


d = f"{base}/bug_dyn"
if have(f"{d}/A/out.log"):
    print("--- B2 one replica, frames every 1 ps\nrun  frames  steps done  failed   max |x|/L over the run   first frame with |x|/L > 1.5 (ps)   last healthy step (ps)")
    R = {}
    for v in "ABC":
        ok_step, last, failed = replica_end(f"{d}/{v}/out.log"); ex = excursions(f"{d}/{v}/w.arc")
        over = np.where(ex > 1.5)[0]; R[v] = (failed, last, ex, over, ok_step)
        print(f" {v}   {len(ex):5d}   {last:8d}   {'yes' if failed else 'no ':3s}        {ex.max():6.3f}                   {(str(over[0] + 1) if len(over) else '-'):>6s}                          {ok_step * 0.002:8.1f}")
    nst = max(R[v][1] for v in "AC")
    check(not R["A"][0] and R["A"][2].max() < 1.5, "B2-A unmodified, no PLUMED: molecules stay wrapped, run completes", f"max |x|/L {R['A'][2].max():.3f}, {R['A'][1]} steps")
    b = R["B"]
    check(b[2].max() > 1.0 and (b[0] or b[1] < nst), "B2-B unmodified with PLUMED: molecules leave the box and the run fails",
          f"max |x|/L {b[2].max():.3f}; " + (f"first frame beyond 1.5 at {b[3][0] + 1} ps; " if len(b[3]) else "no frame beyond 1.5 before the end; ") + f"last healthy step {b[4]} ({b[4] * 0.002:.1f} ps) of {nst}")
    check(not R["C"][0] and R["C"][2].max() < 1.5 and R["C"][1] >= nst, "B2-C patched with PLUMED-WRAPMOL: molecules stay wrapped, run completes", f"max |x|/L {R['C'][2].max():.3f}, {R['C'][1]} steps")
print(f"RESULT {sum(res)}/{len(res)} checks passed")
sys.exit(0 if all(res) else 1)
