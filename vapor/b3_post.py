#!/usr/bin/env python3
"""Post-processing of the B3 runs (Section 5.1): bubble radius and interface
width from the line samples y = 0.5 (<prefix>_line_NNNN.dat), with the
definitions of the paper: R = |x1 - x2|/2 where rho = (rho_v + rho_l)/2, and
W = x2~ - x1~ with rho(x1~) = rho_l - 5%(rho_l - rho_v),
rho(x2~) = rho_v + 5%(rho_l - rho_v), 0 <= x1~ <= x2~ <= 0.5.
rho_v, rho_l: Maxwell states of Table 3 at theta_bc.
Usage: b3_post.py PREFIX THETA_BC [OUTDIR]"""
import sys, glob
import numpy as np

MAXWELL = {0.95: (0.1930, 0.4872), 0.90: (0.1419, 0.5524), 0.85: (0.1066, 0.6024),
           0.80: (0.0799, 0.6442), 0.75: (0.0591, 0.6808)}
RST = {0.90: 0.1916, 0.85: 0.2500, 0.80: 0.2802, 0.75: 0.3000}
WPAPER = {0.90: 0.0123, 0.85: 0.0100, 0.80: 0.0083, 0.75: 0.0070}


def crossings(x, r, level):
    s = np.sign(r - level)
    i = np.where(s[:-1] * s[1:] < 0)[0]
    return [x[k] + (level - r[k]) * (x[k + 1] - x[k]) / (r[k + 1] - r[k]) for k in i]


def analyze(f, th):
    t = float(open(f).readline().split('=')[1].split(',')[0])
    d = np.loadtxt(f)
    x, r = d[:, 0], d[:, 1]
    rv, rl = MAXWELL[th]
    c = crossings(x, r, 0.5 * (rv + rl))
    R = 0.5 * abs(c[-1] - c[0]) if len(c) >= 2 else float('nan')
    m = x <= 0.5
    c1 = crossings(x[m], r[m], rl - 0.05 * (rl - rv))
    c2 = crossings(x[m], r[m], rv + 0.05 * (rl - rv))
    W = (c2[0] - c1[-1]) if c1 and c2 else float('nan')
    return t, R, W, r.min(), r.max()


if __name__ == '__main__':
    prefix, th = sys.argv[1], float(sys.argv[2])
    files = sorted(glob.glob(prefix + '_line_*.dat'))
    rows = [analyze(f, th) for f in files]
    print('# t R W rho_min rho_max   (paper steady state: R_st %s, W %s)'
          % (RST.get(th), WPAPER.get(th)))
    for row in rows:
        print('%g %.5f %.5f %.4f %.4f' % row)
    if len(sys.argv) > 3:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        a = np.array(rows)
        fig, ax = plt.subplots(1, 2, figsize=(10, 4))
        ax[0].plot(a[:, 0], a[:, 1], 'o-')
        if th in RST:
            ax[0].axhline(RST[th], color='k', ls='--', label='R_st (Table 3/4)')
        ax[0].set_xlabel('t'); ax[0].set_ylabel('R'); ax[0].legend()
        d = np.loadtxt(files[-1])
        ax[1].plot(d[:, 0], d[:, 1])
        ax[1].set_xlabel('x'); ax[1].set_ylabel('rho at y = 0.5')
        ax[1].set_title('t = %g' % rows[-1][0])
        fig.suptitle('%s, theta_bc = %g' % (prefix, th))
        fig.tight_layout()
        fig.savefig('%s/%s.png' % (sys.argv[3], prefix.split('/')[-1]), dpi=100)
