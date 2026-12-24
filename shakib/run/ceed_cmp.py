#!/usr/bin/env python3
"""Compare a CPU-path run and a libCEED-path run of shakib (same options).

Usage: ceed_cmp.py <dir_cpu> <dir_ceed> <prefix>
Compares the Newton residual lines of the logs (<prefix>.log), the history
(<prefix>_hist.txt: steady residual, Newton iterations), the nodal output
(<prefix>_nodes.txt) and, if present, the wall output (<prefix>_wall.txt).
Prints one summary line."""
import sys, os, re
import numpy as np

a, b, p = sys.argv[1:4]

def newton(f):
    out = []
    for l in open(f):
        m = re.search(r"Newton iteration\s+(\d+) : \|\|r\|\| = ([0-9.eE+-]+)", l)
        if m: out.append((int(m.group(1)), float(m.group(2))))
    return out

def table(f):
    return np.array([[float(v) for v in l.split()] for l in open(f)
                     if l.strip() and not l.startswith("#")])

def rel(x, y):
    d = np.abs(x - y)
    s = np.maximum(np.abs(x), 1e-300)
    return float(np.max(d / s)) if d.size else 0.0

res = []
na, nb = newton(os.path.join(a, p + ".log")), newton(os.path.join(b, p + ".log"))

def solves(lines):
    out = []
    for i, r in lines:
        if i == 0: out.append([])
        out[-1].append(r)
    return out

sa, sb = solves(na), solves(nb)
same_pat = [len(x) == len(y) for x, y in zip(sa, sb)]
res.append("Newton solves %d/%d, iteration counts equal in %d" %
           (len(sa), len(sb), sum(same_pat)))
# per solve: max relative difference of the lines above 1e-6 r0 of the solve
dev = []
for k, (x, y) in enumerate(zip(sa, sb)):
    m = min(len(x), len(y))
    x, y = np.array(x[:m]), np.array(y[:m])
    big = x > 1e-6 * x[0]
    dev.append(rel(x[big], y[big]))
dev = np.array(dev)
if dev.size:
    bad = np.nonzero(dev > 1e-5)[0]
    res.append("||r|| lines (> 1e-6 r0 of the solve) max rel diff %.1e%s" %
               (dev[dev <= 1e-5].max() if np.any(dev <= 1e-5) else -1,
                "" if not bad.size else
                ", %d solves differ > 1e-5 (first: solve %d, %.1e; worst %.1e)"
                % (bad.size, bad[0] + 1, dev[bad[0]], dev.max())))
ha, hb = table(os.path.join(a, p + "_hist.txt")), table(os.path.join(b, p + "_hist.txt"))
if ha.shape[0] == hb.shape[0]:
    res.append("steps %d, steady res max rel diff %.1e, newton its %s"
               % (ha.shape[0], rel(ha[:, 2], hb[:, 2]),
                  "same" if np.array_equal(ha[:, 4], hb[:, 4]) else "DIFF"))
else:
    res.append("steps DIFF %d vs %d" % (ha.shape[0], hb.shape[0]))
na_, nb_ = table(os.path.join(a, p + "_nodes.txt")), table(os.path.join(b, p + "_nodes.txt"))
# rho u1 u2 T p: diff relative to the max of each field
d = [np.max(np.abs(na_[:, c] - nb_[:, c])) / max(np.max(np.abs(na_[:, c])), 1e-300)
     for c in range(2, 7)]
res.append("nodes (rho,u1,u2,T,p) max diff/max %.1e" % max(d))
wa = os.path.join(a, p + "_wall.txt")
if os.path.exists(wa):
    xa, xb = table(wa), table(os.path.join(b, p + "_wall.txt"))
    d = [np.max(np.abs(xa[:, c] - xb[:, c])) / max(np.max(np.abs(xa[:, c])), 1e-300)
         for c in range(2, 7)]
    res.append("wall fluxes max diff/max %.1e" % max(d))
for l in open(os.path.join(a, p + ".log")):
    if "error" in l:
        la = l.split()[-1]
        lb = [m.split()[-1] for m in open(os.path.join(b, p + ".log")) if m.startswith(l.split(":")[0])][0]
        res.append("%s %s / %s" % (l.split(":")[0], la, lb))
print(p + ": " + "; ".join(res))
