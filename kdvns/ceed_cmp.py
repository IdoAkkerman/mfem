#!/usr/bin/env python3
"""Compare two kdvns runs (CPU path vs libCEED path): Newton residual
histories (from -pl 1 logs) and the statistics files.
Usage: ceed_cmp.py PREFIX_A PREFIX_B   (reads PREFIX.log, PREFIX_stats.dat)"""
import re
import sys

NEWTON = re.compile(r"Newton (\d+): \|R\^C\| = (\S+) .*\|R\^M\| = (\S+) ")


def newton_lines(log):
    out = []
    for line in open(log):
        m = NEWTON.search(line)
        if m:
            out.append((int(m.group(1)), float(m.group(2)), float(m.group(3))))
    return out


def stats(prefix):
    hdr, rows = None, []
    for line in open(prefix + "_stats.dat"):
        if line.startswith("#"):
            hdr = line[1:].split()
        elif line.strip():
            rows.append([float(x) for x in line.split()])
    return hdr, rows


def reldiff(x, y):
    d = abs(x - y)
    s = max(abs(x), abs(y))
    return 0.0 if d == 0.0 else d/s


def main():
    a, b = sys.argv[1], sys.argv[2]
    na, nb = newton_lines(a + ".log"), newton_lines(b + ".log")
    pat_a, pat_b = [n[0] for n in na], [n[0] for n in nb]
    print(f"Newton lines: {len(na)} vs {len(nb)}; iteration pattern "
          f"{'identical' if pat_a == pat_b else 'DIFFERENT'}")
    m = min(len(na), len(nb))
    first = [max(reldiff(na[i][1], nb[i][1]), reldiff(na[i][2], nb[i][2]))
             for i in range(m) if na[i][0] == 0]
    allr = [max(reldiff(na[i][1], nb[i][1]), reldiff(na[i][2], nb[i][2]))
            for i in range(m)]
    if first:
        print(f"  first residual of each solve: max rel. diff {max(first):.2e}")
    if allr:
        print(f"  all Newton lines: max rel. diff {max(allr):.2e}")
        # Differences scaled by the first residual of the solve (per block)
        r0, sc = None, []
        for i in range(m):
            if na[i][0] == 0:
                r0 = na[i]
            sc.append(max(abs(na[i][j] - nb[i][j])/r0[j] if r0[j] > 0 else 0.0
                          for j in (1, 2)))
        print(f"  all Newton lines: max |diff|/(first residual of the solve) "
              f"{max(sc):.2e}")
    ha, ra = stats(a)
    hb, rb = stats(b)
    print(f"steps: {len(ra) - 1} vs {len(rb) - 1}")
    counts = ["newton_its", "lin_its", "rejected", "newton_fails"]
    m = min(len(ra), len(rb))
    for c in counts:
        i = ha.index(c)
        same = all(ra[k][i] == rb[k][i] for k in range(m))
        print(f"  {c}: {'identical' if same else 'DIFFERENT'} "
              f"(final {ra[m-1][i]:.0f} vs {rb[m-1][i]:.0f})")
    worst, wcol = 0.0, ""
    per = []
    for i, c in enumerate(ha):
        if c in counts or c == "step":
            continue
        scale = max(abs(r[i]) for r in ra[:m]) or 1.0
        d = max(abs(ra[k][i] - rb[k][i]) for k in range(m))/scale
        per.append(f"{c} {d:.1e}")
        if d > worst and not c.startswith("mom_"):
            worst, wcol = d, c
    print(f"statistics: max rel. diff (column-scaled, without momentum) {worst:.2e} in {wcol}")
    print("  " + ", ".join(per))
    print("  momentum (exactly conserved, starts at 0): max abs. diff " +
          ", ".join(f"{c} {max(abs(ra[k][ha.index(c)] - rb[k][ha.index(c)]) for k in range(m)):.1e}"
                    for c in ("mom_x", "mom_y", "mom_z")))
    knots(a, b)


def knots(a, b):
    """Final knot values (2D only): rho, u, p."""
    try:
        A = [l.split() for l in open(a + "_knots_final.dat") if not l.startswith("#")]
        B = [l.split() for l in open(b + "_knots_final.dat") if not l.startswith("#")]
    except OSError:
        return
    nv = len(A[0])
    names = ["rho", "u_1", "u_2", "p"]
    d = [0.0]*4
    for ra, rb in zip(A, B):
        for j in range(4):
            x, y = float(ra[nv - 4 + j]), float(rb[nv - 4 + j])
            d[j] = max(d[j], abs(x - y))
    print("final knot values: max abs. diff " +
          ", ".join(f"{n} {v:.1e}" for n, v in zip(names, d)))


if __name__ == "__main__":
    main()
