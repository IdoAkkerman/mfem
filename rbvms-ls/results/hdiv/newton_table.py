#!/usr/bin/env python3
"""Markdown table of CPU path vs libCEED path (and CPU np1 vs np2) per case.
Usage: newton_table.py <ref dir>:<other dir>:<label> ..."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import compare
pairs = [a.split(':') for a in sys.argv[1:]]
cases = sorted(os.listdir(pairs[0][0]))
print('| case | ' + ' | '.join(p[2] for p in pairs) + ' |')
print('|---|' + '---|'*len(pairs))
for c in cases:
    row = []
    for a, b, _ in pairs:
        if not os.path.isdir(os.path.join(b, c)): row.append('-'); continue
        r = compare(os.path.join(a, c), os.path.join(b, c))
        its = 'same its' if r.get('FGMRES iteration lines identical') else 'its differ'
        row.append('%.1e / %s / %.1e' % (r.get('Newton norms max |diff|/max norm', float('nan')),
                                         its, r.get('fields max diff/max', float('nan'))))
    print('| %s | %s |' % (c, ' | '.join(row)))
