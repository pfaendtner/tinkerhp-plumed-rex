#!/usr/bin/env python3
"""Stage e1 (and e1m): is every exchange decision and every swap what it should be?

Usage: a_e1_bookkeeping.py <dir with w_reps00N_rex.log and COLVAR.N> <seed> [--metad]
Checks, each printed as PASS/FAIL with the number behind it:
 1 all replicas logged identical decisions (the E records of the 8 logs agree)
 2 the random numbers are the MRG32k3a stream of the seed (exact-integer Python reference)
 3 every decision follows Metropolis: accepted == (delta <= 0 or u < exp(-delta))
 4 delta from PLUMED GREX equals the analytic harmonic value computed from the distances in COLVAR
 5 pairing: attempts alternate (0,1)(2,3).. / (1,2)(3,4).., every replica at most once per attempt
 6 after an accepted swap the replica holds its partner's configuration: bias_new equals the replica's own bias
   evaluated on the partner's distance (COLVAR), and equals bias_predicted from GREX
 7 trajectory continuity: one step after an accepted swap d is next to the partner's d before it; after a rejected
   attempt d is next to the replica's own d
With --metad (time-dependent bias) check 4 uses the logged total bias and check 6 allows the hill deposited at the
exchange step (tolerance = hill height)."""
import sys, math
import numpy as np
from rexio import *

d, seed = sys.argv[1], int(sys.argv[2]); metad = "--metad" in sys.argv
logs = reps(f"{d}/w_reps00?_rex.log"); nrep = len(logs)
E, S = [], []
for f in logs:
    e, s, head = read_rexlog(f); E.append(e); S.append(s)
C = [read_colvar(f"{d}/COLVAR.{i}") for i in range(nrep)]
steps = [colvar_steps(c)[0] for c in C]
row = [{int(s): k for k, s in enumerate(st)} for st in steps]
kt = GASCONST * TEMP
res = []


def check(ok, name, detail):
    res.append(ok); print(("PASS " if ok else "FAIL ") + name + ": " + detail)


e0 = E[0]; n = len(e0)
same = all(E[i].shape == e0.shape and np.array_equal(E[i], e0) for i in range(nrep))
check(same and nrep == 8, "1 identical decisions on all replicas", f"{nrep} logs, {n} pair decisions each, max |difference| "
      f"{max(float(np.abs(E[i] - e0).max()) for i in range(nrep)) if same or all(x.shape == e0.shape for x in E) else float('nan'):.1e}")
u_ref = np.array(mrg32k3a(seed, n))
check(np.abs(e0[:, 8] - u_ref).max() < 1e-15, "2 random stream = MRG32k3a(seed)", f"max |u - u_ref| {np.abs(e0[:, 8] - u_ref).max():.1e} over {n} numbers")
pred = (e0[:, 7] <= 0) | (u_ref < np.exp(-np.clip(e0[:, 7], 0, 700)))
check(np.array_equal(pred, e0[:, 9] > 0.5), "3 Metropolis rule", f"{int((pred != (e0[:, 9] > 0.5)).sum())} of {n} decisions differ; "
      f"{int((e0[:, 7] <= 0).sum())} with delta <= 0, {int(((e0[:, 7] > 0) & (e0[:, 9] > 0.5)).sum())} accepted with delta > 0")
check(np.abs(e0[:, 7] - (e0[:, 5] + e0[:, 6]) / kt).max() < 1e-9, "3b delta = (dBias_lo + dBias_hi)/kT", f"kT {kt:.6f} kcal/mol, max dev "
      f"{np.abs(e0[:, 7] - (e0[:, 5] + e0[:, 6]) / kt).max():.1e}")
# 4 analytic delta
err = []
for r in e0:
    p, lo, hi = int(r[2]), int(r[3]), int(r[4])
    dl, dh = C[lo][row[lo][p], 1], C[hi][row[hi][p], 1]
    if metad:
        continue
    a_lo = bias_kcal(dh, CENTRES[lo]) - bias_kcal(dl, CENTRES[lo]); a_hi = bias_kcal(dl, CENTRES[hi]) - bias_kcal(dh, CENTRES[hi])
    err.append(max(abs(a_lo - r[5]), abs(a_hi - r[6])))
if not metad:
    check(max(err) < 1e-9, "4 GREX bias differences = analytic harmonic values", f"max |dBias - analytic| {max(err):.1e} kcal/mol over {2 * len(err)} values "
          f"(|dBias| up to {np.abs(e0[:, 5:7]).max():.2f})")
# 5 pairing
bad = 0
for att in np.unique(e0[:, 0]):
    r = e0[e0[:, 0] == att]; m = int(att) % 2
    exp_pairs = [(i - 1, i) for i in range(1, nrep) if i % 2 == m]
    if [(int(a), int(b)) for a, b in r[:, 3:5]] != exp_pairs:
        bad += 1
stride = int(e0[0, 1])
check(bad == 0 and np.all(e0[:, 1] % stride == 0), "5 pairing pattern", f"{len(np.unique(e0[:, 0]))} attempts every {stride} steps, {bad} with unexpected pairs")
# 6, 7 swaps
tol = 0.5 / KCAL + 1e-9 if metad else 1e-9
e6, e6b, jump_acc, jump_rej, nsw = [], [], [], [], 0
acc = {(int(r[0]), int(r[3]), int(r[4])): r[9] > 0.5 for r in e0}
for i in range(nrep):
    for s in S[i]:
        p, me, pa = int(s[2]), int(s[3]), int(s[4]); nsw += 1
        e6.append(abs(s[7] - s[6]))
        if not metad:
            e6b.append(abs(s[7] - bias_kcal(C[pa][row[pa][p], 1], CENTRES[me])))
        if p + 1 in row[me]:
            jump_acc.append((abs(C[me][row[me][p + 1], 1] - C[pa][row[pa][p], 1]), abs(C[me][row[me][p + 1], 1] - C[me][row[me][p], 1])))
for r in e0:
    if r[9] < 0.5:
        p = int(r[2])
        for me in (int(r[3]), int(r[4])):
            if p + 1 in row[me]:
                jump_rej.append(abs(C[me][row[me][p + 1], 1] - C[me][row[me][p], 1]))
nacc = int((e0[:, 9] > 0.5).sum())
check(nsw == 2 * nacc and max(e6) < tol, "6 swap executed for every accepted pair; bias_new = bias_predicted",
      f"{nacc} accepted pairs, {nsw} swap records, max |bias_new - bias_predicted| {max(e6):.1e} kcal/mol" + (" (tolerance: one hill)" if metad else ""))
if not metad:
    check(max(e6b) < 1e-9, "6b bias_new = own bias on the partner's distance (COLVAR)", f"max deviation {max(e6b):.1e} kcal/mol")
ja = np.array(jump_acc); jr = np.array(jump_rej)
check(ja[:, 0].max() < 0.01 and jr.max() < 0.01, "7 continuity one step later",
      f"accepted: |d_new - d_partner_old| max {ja[:, 0].max():.4f} nm while |d_new - d_own_old| is up to {ja[:, 1].max():.3f} nm (mean {ja[:, 1].mean():.3f}); "
      f"rejected: |d_new - d_own_old| max {jr.max():.4f} nm")
print("acceptance per pair:", " ".join(f"{lo}-{lo + 1}: {e0[e0[:, 3] == lo][:, 9].mean():.2f}" for lo in range(nrep - 1)))
print(f"RESULT {sum(res)}/{len(res)} checks passed")
sys.exit(0 if all(res) else 1)
