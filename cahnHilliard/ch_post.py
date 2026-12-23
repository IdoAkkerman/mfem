#!/usr/bin/env python3
"""Post-processing of cahn-hilliard runs.

  ch_post.py stats OUT.png LABEL1=run1_stats.dat LABEL2=run2_stats.dat ...
      M2, M3, M10, E vs t (as Figs. 2-5) and dt vs t (Fig. 16), one panel each.
      Use 'M4,M5' etc. with --moments to choose panels. LABEL=file@A divides
      the integrals (M_k, E, mass) by the domain size A (CH8 on (0,2)^2: @4).
  ch_post.py topo run_knots_final.dat [--cut n1,n2,...] [--png cut.png]
      Topology of the final state from the knot values (threshold 0.5,
      periodic connected components), interface width along cutlines through
      knots (as Figs. 8, 9) and monotonicity of the cutlines.
  ch_post.py snaps OUT.png run_knots_0001.dat run_knots_0005.dat ... [--ncol=n]  (3D: mid-plane slices x,y,z = 1/2 per file)
      2D snapshot panels (as Figs. 6, 10, 11, 21) from knot-value files.
  ch_post.py table run_stats.dat t1 t2 ...
      Moments and energy at given times (interpolated in log t).
"""
import sys
import numpy as np

COLS = dict(step=0, t=1, dt=2, M2=3, M3=4, M4=5, M5=6, M10=7, E=8, mass=9,
            cmin=10, cmax=11, newton=12, lin=13, rej=14, nfail=15)


def load(f):
    d = np.loadtxt(f, comments='#', ndmin=2)
    return d


def cmd_stats(args):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out = args[0]
    panels = ['M2', 'M3', 'M10', 'E', 'dt']
    runs = []
    tmin, tmax, title = 1e-7, None, None
    for a in args[1:]:
        if a.startswith('--moments='):
            panels = a.split('=', 1)[1].split(',')
            continue
        if a.startswith('--tmin='):
            tmin = float(a.split('=', 1)[1])
            continue
        if a.startswith('--tmax='):
            tmax = float(a.split('=', 1)[1])
            continue
        if a.startswith('--title='):
            title = a.split('=', 1)[1]
            continue
        lab, f = a.split('=', 1)
        area = 1.0
        if '@' in f:   # LABEL=file@A: divide the integrals by the area A
            f, area = f.rsplit('@', 1)
            area = float(area)
        d = load(f)
        for c in ('M2', 'M3', 'M4', 'M5', 'M10', 'E', 'mass'):
            d[:, COLS[c]] /= area
        runs.append((lab, d))
    fig, axs = plt.subplots(1, len(panels), figsize=(4.2*len(panels), 3.4))
    styles = ['-', ':', '--', '-.']
    for ax, p in zip(axs, panels):
        for i, (lab, d) in enumerate(runs):
            t = d[1:, 1]
            y = d[1:, COLS[p]]
            if p == 'dt':
                ax.loglog(t, y, styles[i % 4], label=lab, lw=1)
            else:
                ax.semilogx(t, y, styles[i % 4], label=lab, lw=1)
        ax.set_xlabel('t')
        ax.set_ylabel(p)
        ax.grid(alpha=0.3)
        ax.set_xlim(left=tmin, right=tmax)
        if tmax is not None:
            ys = [d[(d[:, 1] >= tmin) & (d[:, 1] <= tmax), COLS[p]] for _, d in runs]
            ys = np.concatenate([y[np.isfinite(y)] for y in ys])
            if len(ys):
                lo, hi = ys.min(), ys.max()
                if p == 'dt':
                    ax.set_ylim(lo/2, hi*2)
                else:
                    pad = 0.05*(hi - lo + 1e-30)
                    ax.set_ylim(lo - pad, hi + pad)
    axs[0].legend()
    if title:
        fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    print('wrote', out)


def load_knots(f):
    with open(f) as fh:
        head = fh.readline()
    N = int(head.split('N =')[1].split(',')[0])
    d = np.loadtxt(f, comments='#')
    dim = (d.shape[1] - 1)//2
    shape = (N + 1,)*dim
    c = np.full(shape, np.nan)
    idx = tuple(d[:, i].astype(int) for i in range(dim))
    c[idx] = d[:, -1]
    return N, dim, c


def components(mask):
    """Periodic connected components of a boolean array (face neighbours).
    Returns a list of (size, wrap) with wrap[d] True if the component
    connects to its own periodic image in direction d."""
    dim = mask.ndim
    shape = mask.shape
    lab = -np.ones(shape, dtype=int)
    unw = {}
    comps = []
    for start in zip(*np.nonzero(mask)):
        if lab[start] >= 0:
            continue
        cid = len(comps)
        lab[start] = cid
        unw[start] = tuple(int(x) for x in start)
        stack = [start]
        size = 0
        wrap = [False]*dim
        while stack:
            p = stack.pop()
            size += 1
            up = unw[p]
            for d in range(dim):
                for s in (-1, 1):
                    uq = list(up)
                    uq[d] += s
                    q = tuple(uq[k] % shape[k] for k in range(dim))
                    if not mask[q]:
                        continue
                    if lab[q] < 0:
                        lab[q] = cid
                        unw[q] = tuple(uq)
                        stack.append(q)
                    else:
                        for k in range(dim):
                            if unw[q][k] != uq[k]:
                                wrap[k] = True
        comps.append((size, wrap))
    return comps


def classify(c, thr=0.5):
    dim = c.ndim
    per = c[tuple(slice(0, -1) for _ in range(dim))]   # drop duplicate knots
    res = {}
    for name, mask in (('low (c<%.2f)' % thr, per < thr), ('high (c>%.2f)' % thr, per >= thr)):
        comps = components(mask)
        comps.sort(key=lambda x: -x[0])
        res[name] = comps
    return res


def shape_name(res, dim):
    """Steady topology from the periodic components of both phases. A phase
    that is one region without self-wrap is a disc/sphere of that phase; if
    the phases are single regions that both wrap, the state is a strip (2D)
    or a cylinder/slab (3D, by the number of wrapping directions of the
    phase that wraps least)."""
    low = [k for k in res if k.startswith('low')][0]
    high = [k for k in res if k.startswith('high')][0]
    lo, hi = res[low], res[high]
    if len(lo) > 1 or len(hi) > 1:
        return '%d + %d separate regions (low + high phase)' % (len(lo), len(hi))
    wl, wh = sum(lo[0][1]), sum(hi[0][1])
    if wl == 0 or wh == 0:
        ph = 'low' if wl == 0 else 'high'
        return ('circle (disc of the %s phase)' if dim == 2 else
                'sphere (blob of the %s phase)') % ph
    if dim == 2:
        return 'strip (both phases wrap)'
    w = min(wl, wh)
    return {1: 'cylinder (one phase wraps in 1 direction)',
            2: 'slab / two planes (both phases wrap in 2 directions)',
            3: 'interconnected (both phases wrap in 3 directions)'}[w]


def cmd_topo(args):
    f = args[0]
    cuts = None
    png = None
    i = 1
    while i < len(args):
        if args[i] == '--cut':
            cuts = [int(x) for x in args[i + 1].split(',')]
            i += 2
        elif args[i] == '--png':
            png = args[i + 1]
            i += 2
        else:
            i += 1
    N, dim, c = load_knots(f)
    print('N = %d, dim = %d, c in [%.4f, %.4f], mean of knot values %.4f'
          % (N, dim, np.nanmin(c), np.nanmax(c), np.nanmean(c)))
    res = classify(c)
    for k, comps in res.items():
        print('  %s: %d components, sizes %s, wraps %s' % (
            k, len(comps), [s for s, _ in comps][:6],
            [w for _, w in comps][:6]))
    print('  topology:', shape_name(res, dim))
    if dim != 2:
        return
    lo, hi = np.nanmin(c), np.nanmax(c)
    # interface width: knots strictly inside (lo + 5%, hi - 5%) of the range
    a, b = lo + 0.05*(hi - lo), hi - 0.05*(hi - lo)
    if cuts is None:
        # cutlines through the centre of the minority phase (periodic mean),
        # plus +-N/16, so that they cross the interface nearly normally
        per = c[:-1, :-1]
        low = per < 0.5
        mino = low if low.sum() < (~low).sum() else ~low
        ang = 2*np.pi*np.arange(N)/N
        wx = mino.sum(axis=1)
        cx = np.angle((wx*np.exp(1j*ang)).sum())
        n0 = int(round((cx % (2*np.pi))/(2*np.pi)*N)) % N
        cuts = sorted(set([(n0 - N//16) % N, n0, (n0 + N//16) % N]))
    widths = []
    mono = True
    for n in cuts:
        y = c[n, :]
        inside = (y > a) & (y < b)
        # count runs of inside knots between plateaus
        runs, cur = [], 0
        for v in inside:
            if v:
                cur += 1
            elif cur:
                runs.append(cur)
                cur = 0
        if cur:
            runs.append(cur)
        widths += runs
        # monotone between consecutive extrema: no local extremum inside the layer
        dy = np.diff(y)
        for j in range(1, len(dy)):
            if inside[j] and dy[j - 1]*dy[j] < 0:
                mono = False
    print('  cutlines x = n/N, n = %s: interface knots per layer (values in '
          '(%.3f, %.3f)) %s -> layer spans <= %d elements; monotone in layers: %s'
          % (cuts, a, b, widths, (max(widths) + 1) if widths else 0, mono))
    if png:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(5, 3.5))
        for n in cuts:
            ax.plot(np.arange(N + 1), c[n, :], 'o-', ms=2.5, lw=1, label='n = %d' % n)
        ax.set_xlabel('m (knot number in y)')
        ax.set_ylabel('c')
        ax.legend()
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(png, dpi=110)
        print('wrote', png)


def cmd_table(args):
    d = load(args[0])
    t = d[:, 1]
    print('%12s %12s %12s %12s %12s %12s' % ('t', 'M2', 'M3', 'M4', 'M10', 'E'))
    for ts in args[1:]:
        ts = float(ts)
        j = np.searchsorted(t, ts)
        if j >= len(t):
            print('%12.4e  (beyond the run, last t = %.3e)' % (ts, t[-1]))
            continue
        r = d[j]
        print('%12.4e %12.5e %12.5e %12.5e %12.5e %12.5e' % (r[1], r[3], r[4], r[5], r[7], r[8]))


def cmd_snaps(args):
    """2D: one panel per file. 3D: one row per file with the mid-planes
    x = 1/2, y = 1/2, z = 1/2 of the knot values."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out = args[0]
    files = [a for a in args[1:] if not a.startswith('--')]
    ncol_opt = [int(a.split('=')[1]) for a in args[1:] if a.startswith('--ncol=')]
    data = []
    for f in files:
        with open(f) as fh:
            head = fh.readline()
        t = float(head.split('t =')[1]) if 't =' in head else float('nan')
        N, dim, c = load_knots(f)
        data.append((t, N, dim, c))
    tlabel = lambda t: 't = %.3e' % t if t < 1e3 else 't = %.1e (final)' % t
    if data and data[0][2] == 3:
        nrow, ncol = len(data), 3
    else:
        n = len(data)
        ncol = ncol_opt[0] if ncol_opt else min(n, 3)
        nrow = (n + ncol - 1)//ncol
    fig, axs = plt.subplots(nrow, ncol, figsize=(3.2*ncol, 3.4*nrow), squeeze=False)
    for ax in axs.flat:
        ax.axis('off')
    kw = dict(origin='lower', cmap='jet', vmin=0.0, vmax=1.0,
              extent=(0, 1, 0, 1), interpolation='bilinear')
    if data and data[0][2] == 3:
        for row, (t, N, dim, c) in zip(axs, data):
            m = N//2
            for d, (ax, sl, lab) in enumerate(zip(
                    row, (c[m, :, :], c[:, m, :], c[:, :, m]),
                    ('x = 1/2 (y,z)', 'y = 1/2 (x,z)', 'z = 1/2 (x,y)'))):
                ax.imshow(sl.T, **kw)
                ax.set_title('%s, %s' % (tlabel(t), lab), fontsize=8)
    else:
        for ax, (t, N, dim, c) in zip(axs.flat, data):
            ax.imshow(c.T, **kw)
            ax.set_title(tlabel(t), fontsize=9)
    fig.tight_layout()
    fig.savefig(out, dpi=100)
    print('wrote', out)


if __name__ == '__main__':
    cmd = sys.argv[1]
    {'stats': cmd_stats, 'topo': cmd_topo, 'table': cmd_table,
     'snaps': cmd_snaps}[cmd](sys.argv[2:])
