# Compare two cahn-hilliard runs (see ceed_cmp.sh): Newton log lines and
# the statistics files. usage: python3 ceed_cmp.py RUN_A RUN_B
import sys, re
def nums(line):
    return [float(x) for x in re.findall(r'[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?', line)]
def newton_lines(f):
    return [l for l in open(f) if 'Newton iteration' in l]
def stats(f):
    return [nums(l) for l in open(f) if not l.startswith('#') and l.strip()]
a, b = sys.argv[1], sys.argv[2]
la, lb = newton_lines(a + '.log'), newton_lines(b + '.log')
maxrel = 0.0; first_diff = None
for i, (x, y) in enumerate(zip(la, lb)):
    nx, ny = nums(x), nums(y)
    if len(nx) != len(ny) or nx[0] != ny[0]:
        first_diff = first_diff or i
        continue
    for u, v in zip(nx[1:], ny[1:]):
        if u != v:
            maxrel = max(maxrel, abs(u - v)/max(abs(u), abs(v), 1e-300))
ident = sum(1 for x, y in zip(la, lb) if x == y)
print(f'Newton lines: {len(la)} vs {len(lb)}, identical text {ident}, '
      f'max rel diff of printed norms {maxrel:.2e}, structural diff at {first_diff}')
sa, sb = stats(a + '_stats.dat'), stats(b + '_stats.dat')
print(f'stats rows: {len(sa)} vs {len(sb)}')
mx = {}
for ra, rb in zip(sa, sb):
    for j, (u, v) in enumerate(zip(ra, rb)):
        d = abs(u - v)/max(abs(u), abs(v), 1e-300) if u != v else 0.0
        mx[j] = max(mx.get(j, 0.0), d)
print('max rel diff per stats column:', ' '.join(f'{j}:{v:.1e}' for j, v in sorted(mx.items())))
hdr = [l for l in open(a + '_stats.dat') if l.startswith('#')]
print(hdr[-1].strip() if hdr else '')
for f in (a, b):
    for l in open(f + '.log'):
        if l.startswith('Done') or 'Newton:' in l or 'final:' in l: print(f, '|', l.rstrip())
# per Newton iteration index: max rel diff of ||r||
per = {}
for x, y in zip(la, lb):
    nx, ny = nums(x), nums(y)
    it = int(nx[0]); u, v = nx[1], ny[1]
    d = abs(u - v)/max(abs(u), abs(v), 1e-300)
    per[it] = max(per.get(it, 0.0), d)
print('max rel diff of ||r|| by Newton iteration:', ' '.join(f'it{k}:{v:.1e}' for k, v in sorted(per.items())))
