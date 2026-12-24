"""Lid-driven cavity, Re = 100: centerline profiles of the runs of
run_ldc.sh against Ghia, Ghia & Shin (1982), Table I/II.

Usage: python3 ldc_compare.py <run dir> <output dir>
Copies centerlines.dat of every case to <output dir>/<case>.dat and prints a
markdown table: max and RMS deviation from Ghia of u_x(0.5, y) and
u_y(x, 0.5) at the Ghia points, the extrema, ||div u||_L2 and ||u||_L2.
"""
import os
import shutil
import sys
import numpy as np

YG = [1.0000, .9766, .9688, .9609, .9531, .8516, .7344, .6172, .5000, .4531,
      .2813, .1719, .1016, .0703, .0625, .0547, 0.0]
UG = [1.0, .84123, .78871, .73722, .68717, .23151, .00332, -.13641, -.20581,
      -.21090, -.15662, -.10150, -.06434, -.04775, -.04192, -.03717, 0.0]
XG = [1.0000, .9688, .9609, .9531, .9453, .9063, .8594, .8047, .5000, .2344,
      .2266, .1563, .0938, .0781, .0703, .0625, 0.0]
VG = [0.0, -.05906, -.07391, -.08864, -.10313, -.16914, -.22445, -.24533,
      .05454, .17527, .17507, .16077, .12317, .10890, .10091, .09233, 0.0]

run, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
cases = []
for r in (4, 5):
    for c in ("hdiv-o1", "hdiv-o2", "h1w-o1", "h1w-o2", "h1s-o1", "h1s-o2"):
        cases.append("%s-r%d" % (c, r))
print("| case | elements | max/RMS dev. u_x | max/RMS dev. u_y | min u_x | "
      "min u_y | max u_y | ||div u||_L2 | ||u||_L2 |")
print("|---|---|---|---|---|---|---|---|---|")
for c in cases:
    f = os.path.join(run, c, "centerlines.dat")
    if not os.path.exists(f):
        continue
    shutil.copy(f, os.path.join(out, c + ".dat"))
    a = np.loadtxt(f)
    u = np.interp(YG, a[:, 0], a[:, 1])
    v = np.interp(XG[::-1], a[:, 2], a[:, 3])[::-1]
    du, dv = u - np.array(UG), v - np.array(VG)
    s = open(os.path.join(run, c, "sample.log")).read().split()
    div, nrm = s[s.index("||div") + 3], s[s.index("||u||_L2") + 2]
    n = 2**int(c[-1])
    print("| %s | %dx%d | %.4f / %.4f | %.4f / %.4f | %.4f | %.4f | %.4f | "
          "%s | %s |" % (c, n, n, abs(du).max(), np.sqrt((du**2).mean()),
                         abs(dv).max(), np.sqrt((dv**2).mean()),
                         a[:, 1].min(), a[:, 3].min(), a[:, 3].max(), div, nrm))
print("| Ghia et al. (129x129) | | | | %.4f | %.4f | %.4f | | |"
      % (min(UG), min(VG), max(VG)))
