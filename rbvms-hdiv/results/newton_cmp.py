"""Compare the Newton residual norms of two rbvms-hdiv logs.

Usage: python3 newton_cmp.py <log a> <log b>
Prints the number of residual norms (momentum and continuity per Newton
iteration), whether the iteration counts agree, and the maximum relative
difference over the norms above 1e-8 times the largest norm (the smaller
ones, e.g. the continuity residual after a tight linear solve, are at the
round-off of the linear solver). The norms are printed with 4 digits. If log
b has '-cc' lines, their largest relative differences are printed too.
"""
import re
import sys

PAT = re.compile(r"^\s*([-+0-9.eE]+|nan|-nan)\t\s*\S+ %$")
CC = re.compile(r"libCEED check: residual rel diff = (\S+), "
                r"Jacobian action rel diff = (\S+)")


def norms(path):
    out = []
    with open(path) as f:
        for line in f:
            m = PAT.match(line.rstrip("\n"))
            if m:
                out.append(float(m.group(1)))
    return out


a, b = norms(sys.argv[1]), norms(sys.argv[2])
same = len(a) == len(b)
floor = 1e-8*max([abs(x) for x in a + b] + [0.0])
rel, n = 0.0, 0
for x, y in zip(a, b):
    s = max(abs(x), abs(y))
    if s > floor:
        rel = max(rel, abs(x - y)/s)
        n += 1
res = jac = 0.0
with open(sys.argv[2]) as f:
    for line in f:
        m = CC.search(line)
        if m:
            res = max(res, float(m.group(1)))
            jac = max(jac, float(m.group(2)))
print("norms %d/%d %s, %d compared, max rel diff %.1e; -cc max res %.1e "
      "jac %.1e" % (len(a), len(b), "same its" if same else "DIFFERENT its",
                    n, rel, res, jac))
