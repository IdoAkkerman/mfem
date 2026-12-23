#!/usr/bin/env python3
"""Separation/reattachment points (sign changes of C_f, linear interpolation)
and wall-quantity samples from a plot_wall.py table: sep.py table.txt"""
import sys
import numpy as np
blocks = open(sys.argv[1]).read().strip().split("\n\n")
print("# label: C_f zero crossings; then x Cp Cf Ch at sample points")
for b in blocks:
    lines = b.strip().split("\n")
    lab = lines[0][2:].split(":")[0]
    d = np.array([[float(v) for v in l.split()] for l in lines[1:]])
    x, cp, cf, ch = d.T
    z = []
    for j in np.where(np.diff(np.sign(cf[x > 0.1])) != 0)[0]:
        xs, cs = x[x > 0.1], cf[x > 0.1]
        z.append(xs[j] - cs[j] * (xs[j + 1] - xs[j]) / (cs[j + 1] - cs[j]))
    print(lab, " ".join("%.3f" % v for v in z))
    for xx in [0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75]:
        j = np.argmin(abs(x - xx))
        print("   %.3f %.4f %.3e %.3e" % (x[j], cp[j], cf[j], ch[j]))
