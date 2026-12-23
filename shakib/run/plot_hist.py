#!/usr/bin/env python3
"""Residual histories: plot_hist.py out.png label1 hist1 label2 hist2 ..."""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
out = sys.argv[1]
fig, ax = plt.subplots(figsize=(6, 4))
for k in range(2, len(sys.argv), 2):
    d = np.loadtxt(sys.argv[k + 1])
    ax.semilogy(np.r_[0, d[:, 0]], np.r_[1, d[:, 3]], label=sys.argv[k])
ax.set_xlabel("time step")
ax.set_ylabel("relative steady residual")
ax.grid(alpha=0.3, which="both")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(out, dpi=120)
