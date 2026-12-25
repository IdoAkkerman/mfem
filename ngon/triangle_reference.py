"""Reference prolongation P of a triangular patch from verify_design.py, in
the block numbering of the C++ implementation (ngon/IMPLEMENTATION.md):
block i = corner i, local direction 0 carries half H_(i-1), direction 1
half H_i, index 0 at the corner, high end at the cuts.

verify_design.Patch uses quads A=(U,V), B=(W,V), C=(U,W); in the C++
convention the blocks are A, B^T, C^T and U = H_2, V = H_0, W = H_1.

Usage: python3 triangle_reference.py p "b0 b1 ..." "..." "..." m0 m1 m2
  breakpoints of the halves H_0, H_1, H_2 (from 0 = corner side to the cut)
  and their smooth rows m_i. Prints the columns of P as a C++ initializer:
  {{block, i, j, value}, ...} per column, each DOF labelled by its smallest
  (block, i, j)."""
import sys
import numpy as np
from verify_design import Patch

def reference(p, H, m):
    U, V, W = H[2], H[0], H[1]
    mU, mV, mW = m[2], m[0], m[1]
    P = Patch(p, [np.array(U, float), np.array(V, float), np.array(W, float)],
              [mU, mV, mW])
    A, B, C = P.I
    blocks = [A, B.T, C.T]
    label = {}
    for b, M in enumerate(blocks):
        for (i, j), d in np.ndenumerate(M):
            l = (b, i, j)
            if d not in label or l < label[d]: label[d] = l
    cols = []
    for c in range(P.P.shape[1]):
        col = [(label[d], P.P[d, c]) for d in np.nonzero(abs(P.P[:, c]) > 1e-15)[0]]
        cols.append(sorted(col))
    return cols

if __name__ == '__main__':
    p = int(sys.argv[1])
    H = [[float(x) for x in a.split()] for a in sys.argv[2:5]]
    m = [int(x) for x in sys.argv[5:8]]
    cols = reference(p, H, m)
    print('// p = %d, halves %s, m = %s: %d columns' % (p, H, m, len(cols)))
    for col in cols:
        print('{' + ', '.join('{%d,%d,%d,%.17g}' % (l[0], l[1], l[2], v) for l, v in col) + '},')
