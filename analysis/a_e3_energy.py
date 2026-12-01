#!/usr/bin/env python3
"""Stage e3: is energy conserved across exchanges (1 fs, exchange attempt every 20 steps)?

Usage: a_e3_energy.py <e3 dir>      (expects rex/ ctl/ fault1/ fault2/ below it)   -> prints checks, writes e3_energy.tsv/png
The runs are constant-energy in practice (thermostat coupling time 1e9 ps; a true NVE run is stopped by Tinker-HP's own
check when a swap changes a replica's energy). Between exchanges each replica conserves
E_r = kinetic + potential (Tinker-HP "E total", printed every step) + its PLUMED bias V_r (COLVAR, every step).
An exchange permutes configurations: the sum over replicas of the Tinker-HP energies is unchanged and the sum of the
biases changes by exactly the logged dBias_lo + dBias_hi of the accepted pairs. Hence
    Q(t) = sum_r [E_tinker,r + V_r](t) - sum over accepted swaps before t of (dBias_lo + dBias_hi)
must be as constant with exchange as without. Compared runs:
    rex     exchange on                 ctl     no exchange (reference)
    fault2  exchange with stale neighbour lists (PLUMED-REX-FAULT 2, deliberately wrong)
    fault1  exchange with the partner's bias force left in the accelerations (PLUMED-REX-FAULT 1, deliberately wrong)."""
import sys, os
import numpy as np
from rexio import *

base = sys.argv[1]; nrep = 8; res = []; out = {}; NSTEP = 20000; BLK = 200


def check(ok, name, detail):
    res.append(ok); print(("PASS " if ok else "FAIL ") + name + ": " + detail)


for run in ("ctl", "rex", "fault1", "fault2"):
    d = f"{base}/{run}"
    if not have(f"{d}/out_0.log"):
        continue
    en = [step_energies(f"{d}/out_{i}.log") for i in range(nrep)]
    ns = int(min(e[:, 0].max() if len(e) else 0 for e in en))
    C = [read_colvar(f"{d}/COLVAR.{i}") for i in range(nrep)]
    off = 0; E = np.zeros((0, 10))
    if os.path.exists(f"{d}/w_reps000_rex.log"):
        E, S, head = read_rexlog(f"{d}/w_reps000_rex.log"); off = int(E[0, 2] - E[0, 1])
    else:
        off = int(colvar_steps(C[0])[0][0]) - 1 if colvar_steps(C[0])[0][0] in (1, 2) else 0
    steps = np.arange(1, ns + 1); et = np.zeros(ns); vb = np.zeros(ns)
    for i in range(nrep):
        e = {int(r[0]): r[1] for r in en[i]}; st = colvar_steps(C[i])[0] - off; v = dict(zip(st.tolist(), (C[i][:, 2] / KCAL).tolist()))
        et += np.array([e.get(s, np.nan) for s in steps]); vb += np.array([v.get(s, np.nan) for s in steps])
    corr = np.zeros(ns); nacc = 0
    for r in E:
        if r[9] > 0.5 and r[1] < ns:
            corr[int(r[1]):] += r[5] + r[6]; nacc += 1               # affects steps after the exchange step
    q = et + vb - corr; t = steps * 0.001

    def fit(y):                                          # 200-step (0.2 ps) block means: removes the step-to-step noise of the
        m = np.isfinite(y); yy, tt = y[m], t[m]          # RESPA kinetic energy; returns drift and scatter about the line
        nb = len(yy) // BLK
        if nb < 3:
            return float("nan"), float("nan")
        yb, tb = yy[:nb * BLK].reshape(nb, BLK).mean(1), tt[:nb * BLK].reshape(nb, BLK).mean(1)
        f = np.polyfit(tb, yb, 1); return f[0], (yb - np.polyval(f, tb)).std()
    sl, sd = fit(q); slr, sdr = fit(et + vb)
    out[run] = dict(t=t, q=q, et=et, vb=vb, corr=corr, slope=sl, sd=sd, sdraw=sdr, nacc=nacc, ns=ns, done=ns >= NSTEP)
    print(f"{run:7s} {ns:6d} steps{'' if ns >= NSTEP else ' (STOPPED EARLY)'}, accepted swaps {nacc:4d}: drift of Q {sl:+9.4f} kcal/mol/ps, "
          f"scatter of 0.2 ps block means about the line {sd:.3f} kcal/mol (without the swap terms {sdr:.3f}); swap terms span {np.ptp(corr):.1f} kcal/mol")
if "rex" in out and "ctl" in out:
    r, c = out["rex"], out["ctl"]; ke = 8 * 648 * 1.5 * GASCONST * TEMP
    check(r["done"] and c["done"] and abs(r["slope"]) < max(3 * abs(c["slope"]), 0.05) and r["sd"] < 1.5 * c["sd"] + 0.1,
          "1 energy conservation with exchange is at the no-exchange level",
          f"drift {r['slope']:+.4f} (exchange, {r['nacc']} accepted swaps) vs {c['slope']:+.4f} (none) kcal/mol/ps; scatter {r['sd']:.3f} vs {c['sd']:.3f} kcal/mol; "
          f"total kinetic energy of the 8 replicas {ke:.0f} kcal/mol")
    check(r["sdraw"] > 3 * r["sd"], "1b the test is sensitive: the logged swap terms are needed to close the balance",
          f"scatter {r['sdraw']:.3f} kcal/mol without them, {r['sd']:.3f} with them (no-exchange run: {c['sd']:.3f})")
if "fault2" in out:
    f2 = out["fault2"]; ref = max(abs(out["rex"]["slope"]), abs(out["ctl"]["slope"]), 0.02)
    check((not f2["done"]) or abs(f2["slope"]) > 10 * ref or f2["sd"] > 10 * out["rex"]["sd"] or f2["sd"] != f2["sd"], "2 negative control: stale neighbour lists are detected",
          (f"run stopped at step {f2['ns']}; " if not f2["done"] else "") + f"drift {f2['slope']:+.3f} kcal/mol/ps, scatter {f2['sd']:.3f} (correct exchange: {out['rex']['slope']:+.4f}, {out['rex']['sd']:.3f})")
if "fault1" in out:
    f1 = out["fault1"]
    print(f"INFO negative control fault1 (stale bias force for half a step): drift {f1['slope']:+.4f} kcal/mol/ps, scatter {f1['sd']:.3f}; this fault is what the force check (stage e2) tests")
with open(f"{base}/e3_energy.tsv", "w") as fh:
    fh.write("run\tt_ps\tQ_kcalmol\tsum_Etinker\tsum_bias\tswap_term\n")
    for run, o in out.items():
        for k in range(0, o["ns"], 10):
            fh.write(f"{run}\t{o['t'][k]:.3f}\t{o['q'][k]:.4f}\t{o['et'][k]:.4f}\t{o['vb'][k]:.4f}\t{o['corr'][k]:.4f}\n")
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6)); col = {"ctl": "k", "rex": "#2a78d6", "fault1": "#8a8a8a", "fault2": "#d6602a"}
    lab = {"ctl": "no exchange", "rex": "exchange", "fault1": "fault 1 (stale bias force)", "fault2": "fault 2 (stale neighbour lists)"}
    for run, o in out.items():
        for a in ax:
            a.plot(o["t"], o["q"] - np.nanmean(o["q"][:20]), c=col[run], lw=0.8, label=lab[run])
    if "rex" in out:
        o = out["rex"]; ax[0].plot(o["t"], o["et"] + o["vb"] - np.nanmean((o["et"] + o["vb"])[:20]), c="#2a78d6", lw=0.5, ls=":", label="exchange, swap terms left out")
    ax[0].set_title("all runs", fontsize=9); ax[1].set_title("zoom", fontsize=9); ax[1].set_ylim(-1.0, 1.0)
    for a in ax:
        a.set_xlabel("time (ps)"); a.set_ylabel("Q − Q(0) (kcal/mol)"); a.grid(alpha=.3)
    ax[0].legend(fontsize=7); fig.tight_layout(); fig.savefig(f"{base}/e3_energy.png", dpi=150)
except ImportError:
    pass
print(f"RESULT {sum(res)}/{len(res)} checks passed")
sys.exit(0 if all(res) else 1)
