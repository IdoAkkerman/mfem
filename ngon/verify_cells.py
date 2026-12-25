"""Smooth spaces on general cells split into one quad/hex per corner (NumPy only).
Usage: python3 verify_cells.py ngon | tet
Each block has named axes; axis name = facet id carrying one half knot vector (boundary -> cut)."""
import sys, itertools, numpy as np
from triangle_patch_prototype import basis, clamp
from verify_design import crossing_matrix, refine

def ngon(n):   # quad i: axis along edge i has half S[i-1]; along edge i-1 has half S[i]
    B = [((i-1) % n, i) for i in range(n)]
    # interface on edge i: (block, normal axis, block, normal axis)
    return B, [(i, (i-1) % n, (i+1) % n, (i+1) % n) for i in range(n)]
def simplex(d):  # block a: axes b != a, half X[b]
    B = [tuple(b for b in range(d+1) if b != a) for a in range(d+1)]
    return B, [(a, b, b, a) for a, b in itertools.combinations(range(d+1), 2)]

class Cell:
    def __init__(s, topo, br, m, p):
        s.B, s.F = topo; s.p = p; s.br = br; s.K = [clamp(list(b), p) for b in br]
        s.nf = nf = [len(k)-p-1 for k in s.K]
        sh = [tuple(nf[a] for a in b) for b in s.B]; off = np.r_[0, np.cumsum([np.prod(x) for x in sh])]
        raw = [np.arange(off[i], off[i+1]).reshape(sh[i]) for i in range(len(sh))]
        par = np.arange(off[-1])
        def find(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        def view(I, blk, ax):  # normal axis first, others sorted by name
            names = list(s.B[blk]); o = [names.index(ax)]+[names.index(k) for k in sorted(set(names)-{ax})]
            return I[blk].transpose(o)
        for a, na, b, nb in s.F:
            for x, y in zip(view(raw, a, na)[-1].ravel(), view(raw, b, nb)[-1].ravel()): par[find(x)] = find(y)
        root = np.array([find(x) for x in range(off[-1])]); u, inv = np.unique(root, return_inverse=True)
        s.I = [inv[r] for r in raw]; s.n = len(u); cols = []; used = set()
        for a, na, b, nb in s.F:
            L, R = view(s.I, a, na), view(s.I, b, nb); run = sorted(set(s.B[a])-{na})
            assert run == sorted(set(s.B[b])-{nb})
            la, lb = br[na][-1], br[nb][-1]
            E = crossing_matrix([x-la for x in s.K[na][-(2*p+1):-(p+1)]], [lb-x for x in s.K[nb][-(2*p+1):-(p+1)]][::-1], p)
            for j in itertools.product(*[range(m[k]) for k in run]):
                d = [L[(i,)+j] for i in range(-p, 0)]+[R[(i,)+j] for i in range(-2, -p-1, -1)]
                assert len(set(d)) == 2*p-1 and not used & set(d), 'rows overlap'; used |= set(d)
                for q in range(p): cols.append((d, E[:, q]))
        cols += [([d], [1.]) for d in range(s.n) if d not in used]
        s.P = np.zeros((s.n, len(cols)))
        for c, (d, v) in enumerate(cols): s.P[d, c] = v

def transfer(C, F):  # clamped coarse -> fine coefficients, block by block
    T = np.zeros((F.n, C.n)); p = C.p; M = []
    for kc, kf in zip(C.K, F.K):
        b = np.unique(kf); x = np.concatenate([np.linspace(l, h, p+3)[1:-1] for l, h in zip(b[:-1], b[1:])])
        M.append(np.linalg.lstsq(basis(kf, p, x), basis(kc, p, x), rcond=None)[0])
    for ax, Ic, If in zip(C.B, C.I, F.I):
        A = np.ones((1, 1))
        for k in ax: A = np.kron(A, M[k])
        T[np.ix_(If.ravel(), Ic.ravel())] = A
    return T
def outside(P, X):   # distance of the columns of X from range(P)
    Q, _ = np.linalg.qr(P); return abs(X-Q@(Q.T@X)).max()

if __name__ == '__main__':
    rng = np.random.default_rng(1); mode = sys.argv[1]
    if mode == 'ngon': cases = [(ngon(n), [int(x) for x in rng.integers(1, 5, n)], p) for n in (3, 5, 6, 7, 8) for p in (2, 3)]
    else: cases = [(simplex(3), h, p) for p, h in ((2, (1, 1, 1, 1)), (2, (1, 2, 3, 2)), (2, (3, 3, 4, 3)), (3, (1, 1, 1, 1)), (3, (2, 1, 3, 2)))]
    for topo, h, p in cases:
        br = [np.r_[0, np.cumsum(rng.uniform(.5, 1.5, k))] for k in h]
        r = [refine(b, k, p, 2) for b, k in zip(br, h)]; fb = [x[0] for x in r]
        C, F, N = Cell(topo, br, h, p), Cell(topo, fb, [x[1] for x in r], p), Cell(topo, fb, [2*k for k in h], p)
        TP = transfer(C, F)@C.P
        out = ['blocks', len(topo[0]), 'p', p, 'halves', tuple(h), 'dofs', C.P.shape[1], '->', F.P.shape[1],
               'full rank', all(np.linalg.matrix_rank(S.P) == S.P.shape[1] for S in (C, F)), 'PoU %.0e' % abs(F.P.sum(1)-1).max(), 'min>=0', F.P.min() > -1e-14,
               'nested %.0e' % outside(F.P, TP), 'naive cap %.0e' % outside(N.P, TP)]
        if mode == 'tet':   # trace on face opposite vertex 3 against the 2D triangle space
            T2 = Cell(simplex(2), fb[:3], [x[1] for x in r[:3]], p); G = np.zeros((T2.n, F.P.shape[1]))
            for a in range(3): G[T2.I[a].ravel()] = F.P[F.I[a][..., 0].ravel()]
            out += ['face trace = triangle space', outside(T2.P, G) < 1e-12 and np.linalg.matrix_rank(G) == T2.P.shape[1]]
        print(*out, flush=True)
