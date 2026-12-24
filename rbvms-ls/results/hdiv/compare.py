#!/usr/bin/env python3
"""Compare two run directories of cases.sh (G1 identity, libCEED vs CPU).

For every case: the solver log lines from the first 'step =' on (Newton and
FGMRES histories, volumes, div u, error norms), the per-step output file
(output_000000.dat, 12 digits) and the saved fields of the last VisIt cycle
(6 digits). Usage: compare.py <dir a> <dir b> [case ...]"""
import sys, os, re, glob

num = re.compile(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?')

def solver_lines(path):
    lines = open(path, errors='replace').read().splitlines()
    for i, l in enumerate(lines):
        if 'step =' in l:
            skip = ('libCEED', 'Device', 'backend', 'Memory configuration')
            return [x for x in lines[i:] if ('time' not in x.lower() or 'time =' in x)
                    and not any(k in x for k in skip)]
    return []

def fields(d):
    roots = sorted(glob.glob(os.path.join(d, 'solution', 'step_0*[0-9]')))
    if not roots: return {}
    last = roots[-1]
    out = {}
    for f in sorted(glob.glob(os.path.join(last, '*'))):
        if os.path.isdir(f):
            for g in glob.glob(os.path.join(f, '*')):
                out[os.path.relpath(g, last)] = g
        else:
            out[os.path.basename(f)] = f
    return out

def field_values(path):
    vals = []
    started = False
    for l in open(path, errors='replace'):
        if not started:
            if l.strip() == '' : started = True
            continue
        vals += [float(x) for x in l.split()]
    return vals

def compare(a, b):
    res = {}
    la, lb = solver_lines(os.path.join(a, 'log.txt')), solver_lines(os.path.join(b, 'log.txt'))
    same_text = (la == lb)
    nlines = sum(1 for x, y in zip(la, lb) if x != y) + abs(len(la) - len(lb))
    res['log identical'] = same_text
    # Newton: ||r|| per field (4 printed digits); FGMRES: iteration counts
    def newton(lines):
        out = []
        for x in lines:
            if x.rstrip().endswith('%') and 'FGMRES' not in x:
                out.append(float(num.findall(x)[0]))
        return out
    def fgmres(lines):
        return [int(re.search(r'iteration +(\d+)', x).group(1))
                for x in lines if 'FGMRES iteration' in x]
    na, nb = newton(la), newton(lb)
    res['Newton norms (count)'] = '%d vs %d' % (len(na), len(nb))
    if len(na) == len(nb):
        res['Newton norms max rel diff'] = max(
            [abs(x - y)/max(abs(x), abs(y), 1e-300) for x, y in zip(na, nb)] + [0.0])
        # absolute differences relative to the largest norm of the run
        big = max([abs(x) for x in na] + [1e-300])
        res['Newton norms max |diff|/max norm'] = max(
            [abs(x - y) for x, y in zip(na, nb)] + [0.0])/big
    res['FGMRES iteration lines identical'] = fgmres(la) == fgmres(lb)
    # Lines that differ, apart from timings, percentages and volume drift
    other = [ (x, y) for x, y in zip(la, lb) if x != y and not x.rstrip().endswith('%')
              and 'time' not in x and 'drift' not in x
              and 'libCEED' not in x and 'Device' not in x and 'backend' not in x
              and 'Memory' not in x]
    res['other differing lines'] = len(other) + abs(len(la) - len(lb))
    res['_other'] = other[:6]
    # output file
    oa, ob = os.path.join(a, 'output_000000.dat'), os.path.join(b, 'output_000000.dat')
    if os.path.exists(oa) and os.path.exists(ob):
        ra = [[float(x) for x in l.split()] for l in open(oa) if not l.startswith('#')]
        rb = [[float(x) for x in l.split()] for l in open(ob) if not l.startswith('#')]
        md = 0.0
        if len(ra) != len(rb): res['dat'] = 'different rows'
        else:
            for x, y in zip(ra, rb):
                for u, v in zip(x[3:8], y[3:8]):   # volumes and div u
                    md = max(md, abs(u - v)/max(abs(u), abs(v), 1e-300))
            res['dat vol/div max rel diff'] = md
            res['dat its identical'] = all(x[8:] == y[8:] for x, y in zip(ra, rb))
    fa, fb = fields(a), fields(b)
    for k in sorted(fa):
        if k in fb and not k.endswith('mesh') and 'mesh.' not in k:
            va, vb = field_values(fa[k]), field_values(fb[k])
            if len(va) != len(vb) or not va: continue
            m = max(abs(x) for x in va) or 1.0
            res.setdefault('fields max diff/max', 0.0)
            res['fields max diff/max'] = max(res['fields max diff/max'], max(abs(x - y) for x, y in zip(va, vb))/m)
    return res

if __name__ == '__main__':
    a, b = sys.argv[1], sys.argv[2]
    cases = sys.argv[3:] or sorted(os.listdir(a))
    for c in cases:
        if not os.path.isdir(os.path.join(a, c)) or not os.path.isdir(os.path.join(b, c)): continue
        r = compare(os.path.join(a, c), os.path.join(b, c))
        print(c)
        for k, v in r.items():
            if k == '_other':
                for x, y in v: print('      < %s\n      > %s' % (x.strip(), y.strip()))
                continue
            print('   %-38s %s' % (k, ('%.2e' % v) if isinstance(v, float) else v))
