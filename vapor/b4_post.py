#!/usr/bin/env python3
"""B4 post-processing from the knot files PREFIX_knots_NNNN.dat: vapor area
fraction, vapor centroid, and the bottom/top interface positions on the
vertical line x = 0.5 (crossings of rho = (rho_min + rho_max)/2).
Migration toward the heated top wall shows as y_bot and y_top increasing.
Usage: b4_post.py PREFIX"""
import glob, sys
import numpy as np


def crossings(y, r, level):
    s = np.sign(r - level)
    i = np.where(s[:-1] * s[1:] < 0)[0]
    return [y[k] + (level - r[k]) * (y[k + 1] - y[k]) / (r[k + 1] - r[k]) for k in i]


prefix = sys.argv[1]
print('# t  area  x_c  y_c  y_bot  y_top  (vapor: rho < (rho_min+rho_max)/2)')
for f in sorted(glob.glob(prefix + '_knots_*.dat')):
    with open(f) as fh:
        t = float(fh.readline().split('t =')[1])
    d = np.loadtxt(f)
    x, y, rho = d[:, 2], d[:, 3], d[:, 4]
    mid = 0.5 * (rho.min() + rho.max())
    v = rho < mid
    col = np.abs(x - 0.5) < 1e-12
    yc, rc = y[col], rho[col]
    o = np.argsort(yc)
    c = crossings(yc[o], rc[o], mid)
    yb, yt = (c[0], c[-1]) if len(c) >= 2 else (float('nan'),) * 2
    print(f'{t:g} {v.mean():.5f} {x[v].mean():.5f} {y[v].mean():.5f} {yb:.5f} {yt:.5f}')
