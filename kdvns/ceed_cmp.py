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
        # Lines that are not converged-level (relative to the solve's first)
        big = []
        r0 = None
        for i in range(m):
            if na[i][0] == 0:
                r0 = na[i]
            if r0 and (na[i][1] > 1e-6*r0[1] or na[i][2] > 1e-6*r0[2]):
                big.append(allr[i])
        if big:
            print(f"  lines above 1e-6 of the solve's first residual: max rel. "
                  f"diff {max(big):.2e}")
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
        if d > worst:
            worst, wcol = d, c
    print(f"statistics: max rel. diff (column-scaled) {worst:.2e} in {wcol}")
    print("  " + ", ".join(per))


if __name__ == "__main__":
    main()
