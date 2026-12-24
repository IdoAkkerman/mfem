"""Convergence table of run_mms.sh summaries.

Usage: python3 mms_table.py <summary> [<summary> ...]
Prints a markdown table per (mesh, order): errors and rates (log2 of the
ratio between successive refinements).
"""
import math
import re
import sys

PAT = re.compile(r"^(\S+) o(\d) r(\d):.*NE = (\d+) \|\|u - u_ex\|\|_L2 = (\S+) "
                 r"\|u - u_ex\|_H1 = (\S+) \|\|p - p_ex\|\|_L2 = (\S+)"
                 r".*\|\|div u\|\|_L2 = (\S+)")
rows = {}
for f in sys.argv[1:]:
    for line in open(f):
        m = PAT.match(line)
        if m:
            k = (m.group(1), int(m.group(2)))
            rows.setdefault(k, {})[int(m.group(3))] = \
                [int(m.group(4))] + [float(m.group(i)) for i in range(5, 9)]
for (mesh, o), d in sorted(rows.items()):
    print("\n%s, pressure order %d (expected rates %d / %d / %d)\n"
          % (mesh, o, o + 1, o, o + 1))
    print("| r | NE | u L2 | rate | u H1 | rate | p L2 | rate | div u L2 |")
    print("|---|---|---|---|---|---|---|---|---|")
    prev = None
    for r in sorted(d):
        ne, eu, eg, ep, dv = d[r]
        rate = ["", "", ""]
        if prev:
            rate = ["%.2f" % math.log2(a/b) for a, b in
                    zip(prev[1:4], (eu, eg, ep))]
        print("| %d | %d | %.3e | %s | %.3e | %s | %.3e | %s | %.1e |"
              % (r, ne, eu, rate[0], eg, rate[1], ep, rate[2], dv))
        prev = d[r]
