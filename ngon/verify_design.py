"""Checks of the rules in DESIGN_mfem_ngon_nurbs.md (NumPy only).
Row = line of DOFs crossing a smooth interface. A row is smooth if its index j < m.
Rule: coarse m = number of spans v; inserting a knot xi gives m += 1 if xi < t_c, else m unchanged,
where t_c = knot[m]."""
import numpy as np
from triangle_patch_prototype import basis, clamp

def crossing_matrix(kl, kr, p):
    """kl, kr: the p knots nearest the cut (cut = 0), left ascending / right ascending.
    Boehm insertion of 0 from multiplicity 1 to p. Returns (2p-1) x p."""
    kn = list(kl)+[0.]+list(kr); E = np.eye(p)
    for _ in range(p-1):
        n = E.shape[0]; k = max(i for i, x in enumerate(kn) if x <= 0.)  # last knot <= 0
        A = np.zeros((n+1, n))
        for i in range(n+1):
            if i <= k-p: a = 1.
            elif i > k: a = 0.
            else:
                # knot index i of the coarse function support [kn[i], kn[i+p]]
                a = (0.-kn[i])/(kn[i+p]-kn[i]) if kn[i+p] > kn[i] else 0.
            if i < n: A[i, i] += a
            if i > 0: A[i, i-1] += 1-a
        E = A@E; kn.insert(k+1, 0.)
    return E

class Patch:
    def __init__(s, p, halves, m):
        """halves: breakpoints of U,V,W (0 = boundary, end = cut); m: smooth rows along each."""
        s.p, s.br = p, halves; s.K = [clamp(list(b), p) for b in halves]
        nf = [len(k)-p-1 for k in s.K]; U, V, W = 0, 1, 2
        s.quads = [(U, V), (W, V), (U, W)]; I = [-np.ones((nf[a], nf[b]), int) for a, b in s.quads]
        A, B, C = I; c = 0
        def num(M):
            nonlocal c
            for ix in np.ndindex(M.shape):
                if M[ix] < 0: M[ix] = c; c += 1
        num(A); B[-1] = A[-1]; C[:, -1] = A[:, -1]; num(B); C[-1] = B[:, -1]; num(C)
        s.I, s.n = I, c; cols = []; used = set()
        for a, b, k, L, R in ((U, W, V, A, B), (V, W, U, A.T, C.T), (V, U, W, B.T, C)):
            la, lb = halves[a][-1], halves[b][-1]
            kl = [x-la for x in s.K[a][-(2*p+1):-(p+1)]]          # p knots before the cut
            kr = [lb-x for x in s.K[b][-(2*p+1):-(p+1)]][::-1]
            E = crossing_matrix(kl, kr, p)
            for j in range(m[k]):
                d = list(L[-p:, j])+list(R[-2:-p-1:-1, j]) if p > 1 else [L[-1, j]]
                assert not used & set(d), 'rows overlap'; used |= set(d)
                for q in range(p): v = np.zeros(c); v[d] = E[:, q]; cols.append(v)
        for d in set(range(c))-used: v = np.zeros(c); v[d] = 1; cols.append(v)
        s.P = np.array(cols).T
    def sample(s, q, x, y, dx=0, dy=0):
        a, b = s.quads[q]; Bx, By = basis(s.K[a], s.p, x, dx), basis(s.K[b], s.p, y, dy)
        M = np.zeros((len(x)*len(y), s.n))
        M[:, s.I[q].ravel()] = np.einsum('xi,yj->xyij', Bx, By).reshape(len(x)*len(y), -1)
        return M

def refine(br, m, p, f):
    K = clamp(list(br), p); tc = K[m]
    new = [l+(h-l)*i/f for l, h in zip(br[:-1], br[1:]) for i in range(1, f)]
    return np.sort(np.r_[br, new]), m+sum(x < tc-1e-12 for x in new)

if __name__ == '__main__':
    rng = np.random.default_rng(0)
    print('p halves       f  dofs  rank PoU-err  C1-jump(smooth part)  nested-err  naive-nested-err  trace-dim')
    for p in (1, 2, 3, 4):
        for n in ((1, 1, 1), (2, 1, 3), (p, p, p), (p+1, p+2, p+4)):
            br = [np.r_[0, np.cumsum(rng.uniform(.5, 1.5, k))] for k in n]   # non-uniform knots
            C = Patch(p, br, list(n))
            for f in (1, 2, 3):
                r = [refine(b, k, p, f) for b, k in zip(br, n)]
                F = Patch(p, [x[0] for x in r], [x[1] for x in r])
                N = Patch(p, [x[0] for x in r], [k*f for k in n])
                pts = [np.concatenate([np.linspace(l, h, p+3)[1:-1] for l, h in zip(b[:-1], b[1:])]) for b in F.br]
                SC, SF, SN = (np.vstack([S.sample(q, pts[a], pts[b]) for q, (a, b) in enumerate(S.quads)])@S.P for S in (C, F, N))
                err = lambda S: abs(S@np.linalg.lstsq(S, SC, rcond=None)[0]-SC).max()
                # derivative jump across cut AB, below the cap (t < t_c)
                tc = F.K[1][r[1][1]]; y = np.linspace(0, tc, 7)[:-1] if tc > 0 else np.array([0.])
                jump = 0. if p == 1 else abs((F.sample(0, np.array([br[0][-1]]), y, 1)+F.sample(1, np.array([br[2][-1]]), y, 1))@F.P).max()
                tr = np.vstack([F.sample(0, pts[0], np.array([0.])), F.sample(1, pts[2], np.array([0.]))])@F.P
                nfull = (n[0]+n[2])*f+p
                td = np.linalg.matrix_rank(tr, tol=1e-9)
                print(p, str(n).ljust(12), f, str(F.P.shape[1]).rjust(5), np.linalg.matrix_rank(F.P) == F.P.shape[1], '%.0e' % abs(F.P.sum(1)-1).max(),
                      'min>=0' if F.P.min() > -1e-14 else 'NEG', 'jump %.0e' % jump, 'nested %.0e' % err(SF), 'naive %.0e' % err(SN), 'trace', td, '=' if td == nfull else '!=', nfull)
