#!/usr/bin/env python3
"""Wall quantities from shakib dumps: C_p, C_f, C_h (consistent fluxes from
<prefix>_wall.txt, [S] 5.3) and the classical derivative-based C_f, C_h
(from <prefix>_nodes.txt, flat-plate meshes only: first node above the wall).

usage: plot_wall.py out.png p_inf label1 prefix1 [label2 prefix2 ...]
Normalization rho_inf = u_inf = 1. C_f = tau_w/(rho u^2/2) with
tau_w = -r_mom.t (t = flow tangent), C_h = (heat flux from the wall into the
fluid)/(rho u^3/2) = -2 q.n = 2 r_energy.
Writes out.png.txt with x C_p C_f C_h (consistent) per run.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out, pinf = sys.argv[1], float(sys.argv[2])
runs = sys.argv[3:]
gamma, cv, Pr, mu0, S = 1.4, 716.5, 0.72, 0.0906, 0.0001406
classical = "--no-classical" not in runs
runs = [r for r in runs if r != "--no-classical"]
fig, axs = plt.subplots(3, 1, figsize=(6.5, 10), sharex=True)
txt = open(out + ".txt", "w")
for k in range(0, len(runs), 2):
    lab, pre = runs[k], runs[k + 1]
    w = np.loadtxt(pre + "_wall.txt")
    w = w[np.argsort(w[:, 0])]
    x, p = w[:, 0], w[:, 2]
    # wall tangent from neighbouring wall nodes (works for ramps)
    tx = np.gradient(w[:, 0]); ty = np.gradient(w[:, 1])
    nrm = np.hypot(tx, ty); tx /= nrm; ty /= nrm
    tau = -(w[:, 4] * tx + w[:, 5] * ty)
    Cp = (p - pinf) / 0.5
    Cf = tau / 0.5
    Ch = w[:, 6] / 0.5
    axs[0].plot(x, Cp, "-", label=lab)
    axs[1].plot(x, Cf, "-", label=lab + " (consistent)")
    axs[2].plot(x, Ch * 1e3, "-", label=lab + " (consistent)")
    txt.write("# %s: x Cp Cf Ch\n" % lab)
    for row in zip(x, Cp, Cf, Ch):
        txt.write("%.6g %.6g %.6g %.6g\n" % row)
    txt.write("\n")
    if classical:
        d = np.loadtxt(pre + "_nodes.txt")
        wall = d[(np.abs(d[:, 1]) < 1e-12) & (d[:, 0] >= -1e-12)]
        y1 = np.min(d[d[:, 1] > 1e-12, 1])
        above = d[np.abs(d[:, 1] - y1) < 1e-9 * max(1, y1)]
        xc, cfc, chc = [], [], []
        for row in wall:
            j = np.argmin(np.abs(above[:, 0] - row[0]))
            Tw = row[5]
            mu = mu0 * Tw ** 1.5 / (Tw + S)
            kap = gamma * cv * mu / Pr
            xc.append(row[0])
            cfc.append(mu * above[j, 3] / y1 / 0.5)
            chc.append(kap * (Tw - above[j, 5]) / y1 / 0.5)
        o = np.argsort(xc)
        axs[1].plot(np.array(xc)[o], np.array(cfc)[o], "x--", ms=3, lw=0.7, label=lab + " (classical)")
        axs[2].plot(np.array(xc)[o], 1e3 * np.array(chc)[o], "x--", ms=3, lw=0.7, label=lab + " (classical)")
axs[0].set_ylabel("C_p")
axs[1].set_ylabel("C_f")
axs[2].set_ylabel("C_h x 1e3")
axs[2].set_xlabel("x")
for a in axs:
    a.grid(alpha=0.3)
    a.legend(fontsize=7)
axs[1].set_ylim(-0.05, 0.5)
axs[2].set_ylim(-2, 25)
fig.tight_layout()
fig.savefig(out, dpi=110)
