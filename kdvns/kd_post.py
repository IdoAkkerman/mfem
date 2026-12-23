#!/usr/bin/env python3
# Post-processing of the kdvns runs (2D knot files and statistics files).
#
#   kd_post.py stats  OUT.png LABEL=prefix_stats.dat [...]   E, Ekin, dt vs t
#   kd_post.py snaps  OUT.png prefix [--ncol 4] [--field rho|p]
#                                       panels of the knot snapshots
#   kd_post.py cut    OUT.png LABEL=knots.dat [...] [--y 0.5]
#                                       cutlines rho(x, y) at knots (Figs. 4, 5)
#   kd_post.py yl     knots.dat [knots2.dat]
#                                       pressure inside/outside, circle fit of
#                                       the rho = 0.353 contour, Young-Laplace
#                                       (46)-(47)
#   kd_post.py table  prefix_stats.dat [t1 t2 ...]   values at selected times
import sys
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load_knots(f):
    """Return (N, t, X, Y, fields dict) of a 2D knot file."""
    N = None
    t = None
    with open(f) as fh:
        h = fh.readline()
        for tok in h.replace(",", " ").split():
            pass
        parts = h.replace(",", "").split()
        for i, p in enumerate(parts):
            if p == "N":
                N = int(parts[i + 2])
            if p == "t":
                t = float(parts[i + 2])
    a = np.loadtxt(f)
    n = N + 1
    sh = (n, n)   # [j, i] since i runs fastest
    X = a[:, 2].reshape(sh)
    Y = a[:, 3].reshape(sh)
    fields = {"rho": a[:, 4].reshape(sh), "ux": a[:, 5].reshape(sh),
              "uy": a[:, 6].reshape(sh), "p": a[:, 7].reshape(sh)}
    return N, t, X, Y, fields


def cmd_stats(args):
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    for spec in args.files:
        lab, f = spec.split("=", 1) if "=" in spec else (spec, spec)
        d = np.loadtxt(f)
        d = d[d[:, 0] > 0] if len(d.shape) > 1 else d
        t, dt, E, Ek = d[:, 1], d[:, 2], d[:, 3], d[:, 4]
        ax[0].plot(t, E, label=lab)
        ax[1].semilogy(t, Ek, label=lab)
        ax[2].semilogy(t, dt, label=lab)
    for a, tl in zip(ax, ["free energy E (36)", "kinetic energy", "time step"]):
        a.set_xlabel("t")
        a.set_title(tl)
        a.legend()
        if args.logt:
            a.set_xscale("log")
    fig.tight_layout()
    fig.savefig(args.out, dpi=120)


def cmd_snaps(args):
    import glob
    files = sorted(glob.glob(args.prefix + "_knots_[0-9]*.dat"))
    if args.every > 1:
        files = files[::args.every]
    n = len(files)
    nc = args.ncol
    nr = (n + nc - 1)//nc
    fig, axs = plt.subplots(nr, nc, figsize=(3*nc, 3*nr), squeeze=False)
    for k, f in enumerate(files):
        N, t, X, Y, F = load_knots(f)
        a = axs[k//nc][k % nc]
        a.pcolormesh(X, Y, F[args.field], shading="gouraud", cmap="viridis",
                     vmin=args.vmin, vmax=args.vmax)
        a.set_title("t = %.3g" % t, fontsize=9)
        a.set_aspect("equal")
        a.set_xticks([])
        a.set_yticks([])
    for k in range(n, nr*nc):
        axs[k//nc][k % nc].axis("off")
    fig.tight_layout()
    fig.savefig(args.out, dpi=110)


def cmd_cut(args):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for spec in args.files:
        lab, f = spec.split("=", 1) if "=" in spec else (spec, spec)
        N, t, X, Y, F = load_knots(f)
        j = int(round(args.y*N))
        ax.plot(X[j, :], F["rho"][j, :], "-o", ms=2, lw=1,
                label="%s (t = %.3g)" % (lab, t))
    ax.set_xlabel("x")
    ax.set_ylabel("rho(x, %.2f)" % args.y)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(args.out, dpi=120)


def circle_fit(px, py):
    """Least-squares circle: algebraic (Kasa) start, then geometric
    Gauss-Newton on sum (|x - c| - R)^2. Returns (cx, cy, R, rms)."""
    A = np.c_[px, py, np.ones_like(px)]
    b = -(px**2 + py**2)
    D, E, Fc = np.linalg.lstsq(A, b, rcond=None)[0]
    cx, cy = -D/2, -E/2
    R = np.sqrt(cx**2 + cy**2 - Fc)
    for _ in range(50):
        dx, dy = px - cx, py - cy
        r = np.sqrt(dx**2 + dy**2)
        res = r - R
        J = np.c_[-dx/r, -dy/r, -np.ones_like(r)]
        step = np.linalg.lstsq(J, -res, rcond=None)[0]
        cx, cy, R = cx + step[0], cy + step[1], R + step[2]
        if np.abs(step).max() < 1e-15:
            break
    res = np.sqrt((px - cx)**2 + (py - cy)**2) - R
    return cx, cy, R, np.sqrt(np.mean(res**2))


def young_laplace(f, level):
    N, t, X, Y, F = load_knots(f)
    rho, p = F["rho"], F["p"]
    cs = plt.contour(X, Y, rho, levels=[level])
    segs = cs.allsegs[0]
    plt.close("all")
    # the bubble: the longest closed contour
    seg = max(segs, key=len)
    px, py = seg[:, 0], seg[:, 1]
    cx, cy, R, rms = circle_fit(px, py)
    # distance to the centre with periodic images
    dx = X - cx
    dx -= np.round(dx)
    dy = Y - cy
    dy -= np.round(dy)
    d = np.sqrt(dx**2 + dy**2)
    inside = d < 0.5*R
    outside = d > R + 0.15
    # bilinear value at the centre
    i = cx*N
    j = cy*N
    i0, j0 = int(np.floor(i)), int(np.floor(j))
    a, b = i - i0, j - j0
    pc = ((1-a)*(1-b)*p[j0, i0] + a*(1-b)*p[j0, i0+1] + (1-a)*b*p[j0+1, i0]
          + a*b*p[j0+1, i0+1])
    far = np.unravel_index(np.argmax(d), d.shape)
    res = dict(N=N, t=t, cx=cx, cy=cy, R=R, rms=rms, npts=len(px),
               nseg=len(segs),
               p_in_centre=pc, p_in_mean=p[inside].mean(),
               p_out_far=p[far], p_out_mean=p[outside].mean(),
               rho_in=rho[inside].mean(), rho_out=rho[outside].mean(),
               p_min=p.min(), p_max=p.max())
    res["dp_centre"] = res["p_in_centre"] - res["p_out_far"]
    res["dp_mean"] = res["p_in_mean"] - res["p_out_mean"]
    return res


def cmd_yl(args):
    rs = []
    for f in args.files:
        r = young_laplace(f, args.level)
        rs.append(r)
        print("%s:" % f)
        print("  N %d, t %.6g, contour rho = %.3f: %d segments, longest %d points"
              % (r["N"], r["t"], args.level, r["nseg"], r["npts"]))
        print("  circle: centre (%.6f, %.6f), R = %.6f, rms residual %.2e"
              % (r["cx"], r["cy"], r["R"], r["rms"]))
        print("  p inside: centre %.6e, mean(d < R/2) %.6e; rho inside %.6f"
              % (r["p_in_centre"], r["p_in_mean"], r["rho_in"]))
        print("  p outside: farthest knot %.6e, mean(d > R + 0.15) %.6e; "
              "rho outside %.6f" % (r["p_out_far"], r["p_out_mean"], r["rho_out"]))
        print("  dp (centre - far) %.6e, dp (means) %.6e; dp*R %.6e"
              % (r["dp_centre"], r["dp_mean"], r["dp_centre"]*r["R"]))
        print("  p range over the knots [%.6e, %.6e]" % (r["p_min"], r["p_max"]))
    if len(rs) == 2:
        a, b = rs
        for key in ("dp_centre", "dp_mean"):
            x, y = a[key]*a["R"], b[key]*b["R"]
            print("Young-Laplace (%s): dp1 R1 = %.6e, dp2 R2 = %.6e, rel. diff "
                  "%.3e" % (key, x, y, abs(x - y)/abs(y)))


def cmd_table(args):
    d = np.loadtxt(args.file)
    for tt in args.times:
        k = np.searchsorted(d[:, 1], tt)
        k = min(k, len(d) - 1)
        r = d[k]
        print("t %.4g (step %d): E %.8g Ekin %.4g mass %.10g rho [%.5f, %.5f] "
              "|u|max %.3g dt %.3g" % (r[1], r[0], r[3], r[4], r[5], r[9], r[10],
                                       r[11], r[2]))


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd")
    a = sp.add_parser("stats")
    a.add_argument("out")
    a.add_argument("files", nargs="+")
    a.add_argument("--logt", action="store_true")
    a = sp.add_parser("snaps")
    a.add_argument("out")
    a.add_argument("prefix")
    a.add_argument("--ncol", type=int, default=4)
    a.add_argument("--every", type=int, default=1)
    a.add_argument("--field", default="rho")
    a.add_argument("--vmin", type=float, default=None)
    a.add_argument("--vmax", type=float, default=None)
    a = sp.add_parser("cut")
    a.add_argument("out")
    a.add_argument("files", nargs="+")
    a.add_argument("--y", type=float, default=0.5)
    a = sp.add_parser("yl")
    a.add_argument("files", nargs="+")
    a.add_argument("--level", type=float, default=0.353)
    a = sp.add_parser("table")
    a.add_argument("file")
    a.add_argument("times", nargs="*", type=float)
    args = ap.parse_args()
    {"stats": cmd_stats, "snaps": cmd_snaps, "cut": cmd_cut, "yl": cmd_yl,
     "table": cmd_table}[args.cmd](args)


if __name__ == "__main__":
    main()
