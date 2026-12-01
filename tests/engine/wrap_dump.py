#!/usr/bin/env python3
"""Write a Tinker xyz from a PLUMED-REX post-swap dump, optionally wrapping every water molecule into the box.
Usage: wrap_dump.py <dump.txt> <template.xyz> <out.xyz> [wrap]   (numpy only)"""
import sys, numpy as np
dump, tpl, out = sys.argv[1:4]; wrap = len(sys.argv) > 4
L = open(dump).read().splitlines(); n = int(L[1].split()[0]); box = np.array([float(v) for v in L[2].split()])
x = np.array([[float(v) for v in l.split()[:3]] for l in L[3:3 + n]])
T = open(tpl).read().splitlines()
if wrap:
    for i in range(0, n, 3):                       # O H H; shift the molecule so that its oxygen is in [-L/2, L/2)
        x[i:i + 3] -= box * np.floor(x[i] / box + 0.5)
with open(out, "w") as f:
    f.write(T[0] + "\n")
    for i in range(n):
        t = T[i + 1].split()
        f.write(f"{i + 1:6d}  {t[1]:2s} {x[i, 0]:22.14f} {x[i, 1]:22.14f} {x[i, 2]:22.14f} {int(t[5]):5d}" + "".join(f" {int(k):5d}" for k in t[6:]) + "\n")
