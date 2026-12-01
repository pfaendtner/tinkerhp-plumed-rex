#!/usr/bin/env python3
"""Stage e4: does replica exchange sample the right ensemble?

Usage: a_e4_sampling.py <e4 dir>     (expects rex/, ctl/ and gr/ below it)   -> prints checks, writes e4_pmf.tsv, e4_pmf.png
The tagged-pair distance d (atoms 1, 13) is umbrella sampled in 8 windows. Three independent estimates of the
potential of mean force between two water oxygens must agree:
  REX   8 windows with exchange (2 x 250 ps, second segment restarted)
  CTL   the same 8 windows without exchange (500 ps)
  g(r)  -kT ln g_OO(r) from an unbiased 1 ns run of the same box (all 23220 O-O pairs)
Umbrella windows give the distribution of d, which contains the volume element: W(d) = -kT ln[P(d)/d^2] + const.
Checks:
 1 per-window mean and standard deviation of d, REX vs CTL (z-scores with block standard errors)
 2 PMF REX vs CTL (binless MBAR, block errors)
 3 PMF REX vs -kT ln g(r) and CTL vs -kT ln g(r)
 4 observed acceptance per pair vs the acceptance predicted from the CTL (no-exchange) samples
 5 replica flow: number of round trips of the configurations along the ladder"""
import sys, math, os
import numpy as np
from rexio import *

base = sys.argv[1]; SKIP_PS = 20.0; STRIDE = 10; kt = GASCONST * TEMP * KCAL      # kJ/mol
c = np.array(CENTRES); nrep = len(c); res = []


def check(ok, name, detail):
    res.append(ok); print(("PASS " if ok else "FAIL ") + name + ": " + detail)


def load(run):
    out = []
    for i in range(nrep):
        fs = sorted({f[:-3] if f.endswith(".gz") else f for f in os.listdir(f"{base}/{run}") if f.startswith("COLVAR")} & {f"COLVAR.{i}", f"COLVAR_seg1.{i}", f"COLVAR_seg2.{i}"})
        segs = []
        for f in fs:
            a = read_colvar(f"{base}/{run}/{f}"); st, dt = colvar_steps(a)
            t_ps = st * STRIDE * 0.002                               # row index x PRINT stride x 2 fs; PLUMED's time column is not used
            segs.append(a[t_ps > (SKIP_PS if f == fs[0] else 0.0), 1])
        out.append(np.concatenate(segs))
    return out


def mbar_pmf(samples, edges):
    """Binless MBAR for harmonic windows -> unbiased weights -> W(d) = -kT ln[P(d)/d^2] in the given bins (kJ/mol)."""
    x = np.concatenate(samples); n = np.array([len(s) for s in samples], float)
    u = 0.5 * KAPPA * (x[None, :] - c[:, None]) ** 2 / kt             # reduced bias of every sample in every window
    f = np.zeros(nrep)
    for _ in range(5000):
        lw = -np.log(np.sum(n[:, None] * np.exp(f[:, None] - u), axis=0))
        fn = -np.log(np.sum(np.exp(lw[None, :] - u), axis=1)); fn -= fn[0]
        if np.abs(fn - f).max() < 1e-10:
            f = fn; break
        f = fn
    w = np.exp(lw - lw.max()); h, _ = np.histogram(x, bins=edges, weights=w)
    mid = 0.5 * (edges[1:] + edges[:-1])
    with np.errstate(divide="ignore"):
        return -kt * np.log(h / mid ** 2)


def pmf_blocks(samples, edges, nb=5):
    full = mbar_pmf(samples, edges)
    bl = np.array([mbar_pmf([np.array_split(s, nb)[k] for s in samples], edges) for k in range(nb)])
    ref = np.isfinite(bl).all(axis=0) & np.isfinite(full)
    bl = bl - np.nanmean(np.where(ref, bl, np.nan), axis=1, keepdims=True); full = full - full[ref].mean()
    return full, bl.std(axis=0, ddof=1) / math.sqrt(nb), ref


def read_arc_oo(path, edges_A):
    """g_OO(r) from a Tinker .arc: histogram of all O-O minimum-image distances."""
    h = np.zeros(len(edges_A) - 1); nfr = 0; fh = xopen(path)
    while True:
        head = fh.readline()
        if not head:
            break
        n = int(head.split()[0]); lines = [fh.readline() for _ in range(n)]
        if len(lines[0].split()) == 6 and lines[0].split()[1].replace(".", "").replace("-", "").isdigit():
            lines = lines[1:] + [fh.readline()]                     # box line present
        o = np.array([[float(t) for t in l.split()[2:5]] for l in lines if l.split()[1] == "O"])
        dv = o[:, None, :] - o[None, :, :]; dv -= BOX * np.round(dv / BOX)
        r = np.sqrt((dv ** 2).sum(-1))[np.triu_indices(len(o), 1)]
        h += np.histogram(r, bins=edges_A)[0]; nfr += 1; no = len(o)
    shell = 4.0 / 3.0 * math.pi * (edges_A[1:] ** 3 - edges_A[:-1] ** 3)
    return h / (nfr * no * (no - 1) / 2.0 * shell / BOX ** 3), nfr, h


rex, ctl = load("rex"), load("ctl")
print(f"samples per window after {SKIP_PS:.0f} ps: REX {len(rex[0])}, CTL {len(ctl[0])} (COLVAR every 10 steps = 20 fs)")
# 1 window statistics
zmax = 0; print("window  centre   <d> REX   <d> CTL    z     sd REX   sd CTL    z")
for i in range(nrep):
    m1, m2, s1, s2 = rex[i].mean(), ctl[i].mean(), rex[i].std(), ctl[i].std()
    em = math.hypot(block_sem(rex[i]), block_sem(ctl[i]))
    es = math.hypot(block_sem((rex[i] - m1) ** 2), block_sem((ctl[i] - m2) ** 2)) / (2 * s1)
    z1, z2 = (m1 - m2) / em, (s1 - s2) / es; zmax = max(zmax, abs(z1), abs(z2))
    print(f"  {i}     {c[i]:.2f}   {m1:.4f}   {m2:.4f}  {z1:+5.2f}   {s1:.4f}   {s2:.4f}  {z2:+5.2f}")
check(zmax < 3.5, "1 window means and widths, REX vs CTL", f"largest |z| {zmax:.2f} over 16 comparisons (5 blocks each)")
# 2, 3 PMFs
edges = np.arange(0.25, 0.5501, 0.01); mid = 0.5 * (edges[1:] + edges[:-1])
wr, er, okr = pmf_blocks(rex, edges); wc, ec, okc = pmf_blocks(ctl, edges)
g, nfr, hraw = read_arc_oo(f"{base}/gr/w.arc", edges * 10.0)
blocks = None
wg = -kt * np.log(g); ok = okr & okc & np.isfinite(wg)
wr -= wr[ok].mean(); wc -= wc[ok].mean(); wg -= wg[ok].mean()
eg = kt / np.sqrt(np.maximum(hraw, 1.0)) * 3.0                      # counting error x3 for time correlation
d_rc = wr - wc; z_rc = d_rc[ok] / np.hypot(er, ec)[ok]
check(np.abs(d_rc[ok]).max() < 1.0 and np.sqrt((z_rc ** 2).mean()) < 2.0, "2 PMF, REX vs CTL",
      f"max |difference| {np.abs(d_rc[ok]).max():.2f} kJ/mol, RMS {np.sqrt((d_rc[ok] ** 2).mean()):.2f}, RMS z {np.sqrt((z_rc ** 2).mean()):.2f} over {ok.sum()} bins "
      f"(PMF range {np.ptp(wr[ok]):.1f} kJ/mol)")
for lab, w, e in (("REX", wr, er), ("CTL", wc, ec)):
    dd = (w - wg)[ok]
    check(np.abs(dd).max() < 1.0, f"3 PMF, {lab} vs -kT ln g(r)", f"max |difference| {np.abs(dd).max():.2f} kJ/mol, RMS {np.sqrt((dd ** 2).mean()):.2f} over {ok.sum()} bins "
          f"({nfr} frames, first g(r) peak {g.max():.2f} at {mid[g.argmax()]:.3f} nm)")
with open(f"{base}/e4_pmf.tsv", "w") as fh:
    fh.write("d_nm\tW_rex_kJmol\terr\tW_ctl_kJmol\terr\tW_gr_kJmol\tg_OO\n")
    for k in range(len(mid)):
        fh.write(f"{mid[k]:.3f}\t{wr[k]:.3f}\t{er[k]:.3f}\t{wc[k]:.3f}\t{ec[k]:.3f}\t{wg[k]:.3f}\t{g[k]:.4f}\n")
# 4 acceptance
E, S, head = read_rexlog(f"{base}/rex/w_reps000_rex.log"); rng = np.random.default_rng(0); worst = 0
print("pair   observed   predicted from CTL    z")
for lo in range(nrep - 1):
    a = E[E[:, 3] == lo][:, 9]; obs = a.mean(); eo = block_sem(a, 10)
    x1 = rng.choice(ctl[lo], 400000); x2 = rng.choice(ctl[lo + 1], 400000)
    dl = 0.5 * KAPPA * ((x2 - c[lo]) ** 2 - (x1 - c[lo]) ** 2 + (x1 - c[lo + 1]) ** 2 - (x2 - c[lo + 1]) ** 2) / kt
    pa = np.minimum(1.0, np.exp(-np.clip(dl, -700, 700)))
    bl = [np.minimum(1.0, np.exp(-np.clip(0.5 * KAPPA * ((b2 - c[lo]) ** 2 - (b1 - c[lo]) ** 2 + (b1 - c[lo + 1]) ** 2 - (b2 - c[lo + 1]) ** 2) / kt, -700, 700))).mean()
          for b1, b2 in ((rng.choice(p, 100000), rng.choice(q, 100000)) for p, q in zip(np.array_split(ctl[lo], 5), np.array_split(ctl[lo + 1], 5)))]
    ep = np.std(bl, ddof=1) / math.sqrt(5); z = (obs - pa.mean()) / math.hypot(eo, ep); worst = max(worst, abs(z))
    print(f" {lo}-{lo + 1}    {obs:.3f} +- {eo:.3f}    {pa.mean():.3f} +- {ep:.3f}    {z:+5.2f}   ({len(a)} attempts)")
check(worst < 3.5, "4 acceptance, observed vs predicted from the no-exchange run", f"largest |z| {worst:.2f} over {nrep - 1} pairs")
# 5 replica flow (attempt counters restart in the second segment; the order of records in the log is the time order)
walker = list(range(nrep)); state = [0] * nrep; trips = 0
for r in E:
    if r[9] > 0.5:
        lo, hi = int(r[3]), int(r[4]); walker[lo], walker[hi] = walker[hi], walker[lo]
    for slot in (0, nrep - 1):
        w = walker[slot]
        if slot == 0 and state[w] == 2:
            trips += 1; state[w] = 1
        elif slot == 0:
            state[w] = 1
        elif slot == nrep - 1 and state[w] == 1:
            state[w] = 2
check(trips > 0, "5 replica flow", f"{trips} complete round trips (bottom-top-bottom) of configurations in {int(len(E))} pair decisions; overall acceptance {E[:, 9].mean():.3f}")
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8))
    ax[0].plot(mid[ok], wg[ok], "-", c="k", lw=1.2, label="−kT ln g(r), unbiased run")
    ax[0].errorbar(mid[ok], wr[ok], er[ok], fmt="o", ms=4, c="#2a78d6", label="8 windows, exchange (PLUMED-REX)")
    ax[0].errorbar(mid[ok], wc[ok], ec[ok], fmt="s", ms=4, mfc="none", c="#d6602a", label="8 windows, no exchange")
    ax[0].set_xlabel("O–O distance (nm)"); ax[0].set_ylabel("W (kJ/mol)"); ax[0].legend(fontsize=8); ax[0].grid(alpha=.3)
    ax[1].axhline(0, c="k", lw=.8); ax[1].errorbar(mid[ok], (wr - wg)[ok], er[ok], fmt="o", ms=4, c="#2a78d6", label="exchange − g(r)")
    ax[1].errorbar(mid[ok], (wc - wg)[ok], ec[ok], fmt="s", ms=4, mfc="none", c="#d6602a", label="no exchange − g(r)")
    ax[1].set_xlabel("O–O distance (nm)"); ax[1].set_ylabel("difference (kJ/mol)"); ax[1].set_ylim(-1.5, 1.5); ax[1].legend(fontsize=8); ax[1].grid(alpha=.3)
    fig.tight_layout(); fig.savefig(f"{base}/e4_pmf.png", dpi=150)
except ImportError:
    pass
print(f"RESULT {sum(res)}/{len(res)} checks passed")
sys.exit(0 if all(res) else 1)
