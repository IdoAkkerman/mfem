#!/usr/bin/env python3
"""Line cut of shakib node dumps (<prefix>_nodes.txt).

usage: plot_cut.py out.png var line=value [xlim] -- label1 file1 label2 file2 ...
  var:  rho, u1, u2, T, p, Mach
  line: y=0.25 (nodes with |y-0.25| < tol, plotted against x) or x=0.9
  exact curves can be given as label 'exact:<file>' with columns s value.
Also writes out.png.txt with the plotted columns.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

cols = {"x": 0, "y": 1, "rho": 2, "u1": 3, "u2": 4, "T": 5, "p": 6, "Mach": 7}
out, var, line = sys.argv[1], sys.argv[2], sys.argv[3]
rest = sys.argv[4:]
xlim = None
if rest and rest[0] != "--":
    xlim = [float(v) for v in rest[0].split(",")]
    rest = rest[1:]
rest = rest[1:]
ax_name, val = line.split("=")
val = float(val)
other = "x" if ax_name == "y" else "y"
fig, ax = plt.subplots(figsize=(6, 4))
txt = []
styles = ["-o", "-s", "-^", "-v", "-d", "-x", "-+"]
for k in range(0, len(rest), 2):
    lab, fn = rest[k], rest[k + 1]
    d = np.loadtxt(fn)
    if d.ndim == 1:
        d = d[None, :]
    if d.shape[1] == 2:
        ax.plot(d[:, 0], d[:, 1], "k--", label=lab)
        continue
    c = d[:, cols[ax_name]]
    tol = 1e-3 * (np.ptp(c) + 1e-300) + 1e-12
    # nearest line of nodes
    dist = np.abs(c - val)
    sel = dist <= dist.min() + tol
    s = d[sel, cols[other]]
    v = d[sel, cols[var]]
    o = np.argsort(s)
    ax.plot(s[o], v[o], styles[(k // 2) % len(styles)], ms=3, label=lab)
    txt.append((lab, s[o], v[o]))
ax.set_xlabel(other)
ax.set_ylabel(var)
if xlim:
    ax.set_xlim(xlim)
ax.set_title("%s along %s" % (var, line))
ax.legend(fontsize=8)
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(out, dpi=120)
with open(out + ".txt", "w") as f:
    for lab, s, v in txt:
        f.write("# %s\n" % lab)
        for a, b in zip(s, v):
            f.write("%.8g %.8g\n" % (a, b))
        f.write("\n")
