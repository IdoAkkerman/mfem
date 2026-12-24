"""Compare a CPU and a libCEED run of ceed_cmp.sh: Newton residual histories,
statistics (_stats.dat) and the L2 difference of the final solutions.
Usage: python3 ceed_cmp.py NAME (in runs-ceed/)."""
import re
import sys

name = sys.argv[1]


def newton(log):
    r = []
    for line in open(log):
        m = re.match(r'Newton iteration\s+(\d+) : \|\|r\|\| = (\S+?),?\s', line + ' ')
        if m:
            r.append((int(m.group(1)), float(m.group(2))))
    return r


def stats(f):
    rows = []
    for line in open(f):
        if line.startswith('#'):
            continue
        rows.append([float(x) for x in line.split()])
    return rows


def rel(a, b):
    s = max(abs(a), abs(b))
    return abs(a - b) / s if s > 0 else 0.0


nc, ng = newton(name + '_cpu.log'), newton(name + '_ceed.log')
same_its = [i for i, _ in nc] == [i for i, _ in ng]
# first residual of each solve; all residuals above 1e-8 ||r_0|| of their
# solve (below that the size is set by round-off and the linear tolerance)
first, allr, r0 = [], [], 1.0
for a, b in zip(nc, ng):
    if a[0] == 0:
        r0 = a[1]
        first.append(rel(a[1], b[1]))
    if a[1] > 1e-8 * r0:
        allr.append(rel(a[1], b[1]))
sc, sg = stats(name + '_cpu_stats.dat'), stats(name + '_ceed_stats.dat')
cols = ('step t mass mom_x mom_y mom_z H E rho_min rho_max theta_min '
        'theta_max umax newton_its linear_its').split()
print(f'{name}: Newton lines {len(nc)} / {len(ng)}, iteration pattern '
      f'{"identical" if same_its else "DIFFERENT"}')
if first:
    print(f'  ||r_0|| per solve: max rel diff {max(first):.2e}')
if allr:
    print(f'  ||r|| > 1e-8 ||r_0|| ({len(allr)} lines): max rel diff '
          f'{max(allr):.2e}')
print(f'  stats rows {len(sc)} / {len(sg)}')
for j, c in enumerate(cols):
    if j < 2:
        continue
    # relative to the largest value of the column (mass, H, E, ...)
    scale = max((abs(a[j]) for a in sc), default=0.0)
    d = max((abs(a[j] - b[j]) for a, b in zip(sc, sg)), default=0.0)
    if c in ('newton_its', 'linear_its'):
        same = all(a[j] == b[j] for a, b in zip(sc, sg))
        print(f'  {c}: {"identical" if same else "DIFFERENT"} '
              f'(totals {sum(a[j] for a in sc):.0f} / {sum(b[j] for b in sg):.0f})')
    elif scale > 0:
        print(f'  {c}: max diff {d:.2e} (scale {scale:.2e}, rel {d/scale:.2e})')
    else:
        print(f'  {c}: max diff {d:.2e} (column zero on the CPU path)')
for line in open(name + '_ceed.log'):
    if line.startswith('L2 difference'):
        print('  final solution, ' + line.strip())
