#!/usr/bin/env python3
"""Post-processing of the B2 runs (two bubbles, Section 4.2).

  b2_post.py richardson NP   reference (4 X_{1e-4} - X_{2e-4})/3 at t = 1
  b2_post.py table2          Table 2 from b2_t1_dt*_refdiff.dat
  b2_post.py plots OUTDIR    entropy/energy vs t (Fig. 9a), profiles (Figs. 7, 8)
Run in runs/b2 of the build directory."""
import sys, glob, struct, math
import numpy as np


def read_vec(f):
    with open(f, 'rb') as fh:
        n = struct.unpack('i', fh.read(4))[0]
        return np.frombuffer(fh.read(8 * n), dtype=np.float64)


def write_vec(f, v):
    with open(f, 'wb') as fh:
        fh.write(struct.pack('i', v.size))
        fh.write(v.astype(np.float64).tobytes())


def richardson(npr):
    for r in range(npr):
        a = read_vec('b2_t1_dt2e-4.vec.%d' % r)
        b = read_vec('b2_t1_dt1e-4.vec.%d' % r)
        write_vec('b2_t1_ref.vec.%d' % r, (4 * b - a) / 3)


PAPER2 = {5e-2: (8.40e-5, 2.69e-4, 2.70e-5), 1e-2: (4.02e-6, 6.57e-6, 1.50e-6),
          5e-3: (1.02e-6, 1.64e-6, 3.83e-7), 1e-3: (4.14e-8, 6.54e-8, 1.56e-8),
          5e-4: (1.04e-8, 1.64e-8, 3.93e-9)}


def table2():
    rows = []
    for f in glob.glob('b2_cmp_dt*_refdiff.dat'):
        v = [float(x) for x in open(f).read().split()]
        rows.append(v)
    rows.sort(key=lambda r: -r[0])
    print('| dt | Y1 ours | Y1 paper | Y2 ours | Y2 paper | Y3 ours | Y3 paper |')
    print('|---|---|---|---|---|---|---|')
    for r in rows:
        p = PAPER2.get(r[0], (float('nan'),) * 3)
        print('| %g | %.3e | %.2e | %.3e | %.2e | %.3e | %.2e |'
              % (r[0], r[1], p[0], r[2], p[1], r[3], p[2]))
    print('\nOrders (ours):\n\n| dt | Y1 | Y2 | Y3 |\n|---|---|---|---|')
    for a, b in zip(rows[:-1], rows[1:]):
        o = [math.log(a[i] / b[i]) / math.log(a[0] / b[0]) for i in (1, 2, 3)]
        print('| %g | %.2f | %.2f | %.2f |' % (b[0], *o))


def plots(outdir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    runs = sorted(glob.glob('b2_T10_dt*_stats.dat'),
                  key=lambda f: -float(f.split('dt')[1].split('_')[0]))
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    for f in runs:
        d = np.loadtxt(f)
        lab = 'dt = ' + f.split('dt')[1].split('_')[0]
        ax[0].plot(d[:, 1], d[:, 6], label=lab)
        ax[1].plot(d[:, 1], d[:, 7] - d[0, 7], label=lab)
        ax[2].plot(d[:, 1], d[:, 11], label=lab)
        dH = np.diff(d[:, 6])
        print('%s: steps %d, t_end %.4g, H %.10f -> %.10f, max dH %.3e, '
              'steps with dH > 0: %d, E - E0 at end %.3e, max |mass - mass0| %.2e'
              % (f, len(d) - 1, d[-1, 1], d[0, 6], d[-1, 6], dH.max(),
                 (dH > 0).sum(), d[-1, 7] - d[0, 7], abs(d[:, 2] - d[0, 2]).max()))
    ax[0].set_title('entropy  int H dx  (Fig. 9a)')
    ax[1].set_title('energy drift  int rhoE - int rhoE(0)')
    ax[2].set_title('max theta')
    for a in ax:
        a.set_xlabel('t')
        a.legend()
    fig.tight_layout()
    fig.savefig(outdir + '/b2_entropy.png', dpi=110)
    # profiles of the finest T = 10 run at the times of Figs. 7 and 8
    fine = runs[-1]
    base = fine.replace('_stats.dat', '')
    fig, ax = plt.subplots(2, 6, figsize=(22, 6.5))
    for j, (t, cyc) in enumerate([(0.0, 0), (0.1, 1), (0.5, 5), (1.0, 10),
                                  (2.0, 20), (10.0, 100)]):
        fl = '%s_profile_%04d.dat' % (base, cyc)
        try:
            d = np.loadtxt(fl)
        except OSError:
            continue
        ax[0, j].plot(d[:, 0], d[:, 1])
        ax[0, j].set_ylim(0.05, 0.65)
        ax[0, j].set_title('rho, t = %g' % t)
        ax[1, j].plot(d[:, 0], d[:, 3], 'r')
        ax[1, j].set_ylim(0.86, 0.96)
        ax[1, j].set_title('theta, t = %g' % t)
        print('t = %g: rho in [%.4f, %.4f], theta in [%.4f, %.4f]'
              % (t, d[:, 1].min(), d[:, 1].max(), d[:, 3].min(), d[:, 3].max()))
    fig.suptitle(base)
    fig.tight_layout()
    fig.savefig(outdir + '/b2_profiles.png', dpi=100)


if __name__ == '__main__':
    if sys.argv[1] == 'richardson':
        richardson(int(sys.argv[2]))
    elif sys.argv[1] == 'table2':
        table2()
    else:
        plots(sys.argv[2] if len(sys.argv) > 2 else '.')
