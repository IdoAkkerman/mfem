#!/usr/bin/env python3
"""B4 post-processing: vapor centroid and area against time from the knot files.
Usage: b4_post.py PREFIX [rho_cut]   (reads PREFIX_knots_NNNN.dat)"""
import glob, sys
import numpy as np

prefix = sys.argv[1]
cut = float(sys.argv[2]) if len(sys.argv) > 2 else 0.35
print('# t  area(rho<cut)  x_c  y_c')
for f in sorted(glob.glob(prefix + '_knots_*.dat')):
    with open(f) as fh:
        t = float(fh.readline().split('t =')[1])
    d = np.loadtxt(f)
    x, y, rho = d[:, 2], d[:, 3], d[:, 4]
    w = np.clip(cut - rho, 0, None)   # vapor indicator weight
    v = rho < cut
    area = v.mean()                   # fraction of knots (uniform mesh)
    print(f'{t:g} {area:.5f} {np.sum(w*x)/np.sum(w):.5f} {np.sum(w*y)/np.sum(w):.5f}')
