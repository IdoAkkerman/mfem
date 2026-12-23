#!/usr/bin/env python3
"""Figs. 3.3.2-3.3.3 of [S]: L2 and H1 errors of the 1D model problem."""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
prefix, out = sys.argv[1], sys.argv[2]
names = ["tau = 0", "tau_opt", "tau_adv", "tau_gen", "tau_mod"]
fig, axs = plt.subplots(2, 2, figsize=(10, 8))
for col, p in enumerate(["linear", "quadratic"]):
    d = np.loadtxt("%s_%s.txt" % (prefix, p))
    for row, (off, nm) in enumerate([(2, "L2"), (7, "H1 seminorm")]):
        ax = axs[row, col]
        for t in range(5):
            ax.loglog(d[:, 0], d[:, off + t], "-o", ms=3, label=names[t])
        ax.axvline(2.0 / 100.0, color="k", ls=":", lw=0.8)  # alpha = 1
        ax.set_title("%s elements, %s error" % (p, nm))
        ax.set_xlabel("h")
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig(out, dpi=110)
