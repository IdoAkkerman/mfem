"""Can the cap keep more than C0? (decision 4 of the ngon-patches job; NumPy only)

An n-gon cell = n quads (verify_cells.ngon). Across a cut, a row of C0 DOFs
(fixed running index j) is smooth if it satisfies the C^k conditions (the
derivative jumps of order 1..k vanish at the cut). The design keeps C^(p-1)
for the rows j < m (m from the fixed parametric cap t_c) and leaves the cap
rows j >= m C0 (S0). Variants with more smoothness in the cap:

  S1  C^(p-1) on every row (no cap at all)
  S2  C^(p-1) on rows j < m, C^1 on the cap rows (p >= 3; p = 2: = S1)
  S3  as S1 but the last row (the one through the centre DOF) left C0

Every space is the null space of its constraints (over the C0 DOFs of the
blocks). For each: dimension, whether the constants are in it (partition of
unity), whether the design's non-negative local basis exists (S0 only: the
null-space spaces have no local non-negative basis construction), nesting
under refinement (distance of the transferred coarse space from the fine
one), the geometry (harmonic fit in the space, boundary = C0 split of the
straight polygon), its Jacobian, and the L2 / H1 errors of the L2
projection of a smooth function with rates.

Usage: python3 cap_study.py [n] [p ...]     (default n = 3, p = 2 3)
"""
import sys
import numpy as np
from triangle_patch_prototype import basis, clamp
from verify_design import refine
from verify_cells import Cell, ngon, transfer, outside


def end_derivs(K, p, k):
    """Derivatives of order 1..k at the high end of the clamped knots K of
    the last p+1 basis functions: (k, p+1), exact (polynomial fit on the
    last span)."""
    a, b = K[-(p + 2)], K[-1]
    x = np.linspace(a, b, p + 1)
    N = basis(K, p, x)[:, -(p + 1):]
    V = np.vander(x - b, p + 1, increasing=True)   # monomials around b
    C = np.linalg.solve(V, N)                       # coefficients
    import math
    return np.array([C[r] * math.factorial(r) for r in range(1, k + 1)])


def constraints(C, rows):
    """rows(cut index, running index j, n_run) -> k (continuity of the row,
    0: none). The constraint matrix over the C0 DOFs of the cell C."""
    p = C.p
    out = []
    for f, (a, na, b, nb) in enumerate(C.F):
        names_a, names_b = list(C.B[a]), list(C.B[b])
        La = C.I[a].transpose([names_a.index(na), 1 - names_a.index(na)])
        Lb = C.I[b].transpose([names_b.index(nb), 1 - names_b.index(nb)])
        nrun = La.shape[1]
        for j in range(nrun):
            k = rows(f, j, nrun)
            if k <= 0:
                continue
            Da = end_derivs(C.K[na], p, k)   # along a towards the cut
            Db = end_derivs(C.K[nb], p, k)   # along b towards the cut
            for r in range(k):
                row = np.zeros(C.n)
                da = La[-(p + 1):, j]
                db = Lb[-(p + 1):, j]
                # continuing parameter on side b runs backwards: (-1)^r
                np.add.at(row, da, Da[r])
                np.add.at(row, db, -((-1) ** (r + 1)) * Db[r])
                out.append(row)
    return np.array(out) if out else np.zeros((0, C.n))


def nullspace(D, n, tol=1e-10):
    if D.shape[0] == 0:
        return np.eye(n)
    u, s, vt = np.linalg.svd(D)
    r = int((s > tol * s.max()).sum())
    return vt[r:].T


def polygon(n):
    if n == 3:
        return np.array([[0, 0], [1, 0], [0.3, 0.9]])
    t = 2 * np.pi * np.arange(n) / n + 0.1
    return np.c_[np.cos(t), np.sin(t)]


def tables(C, ng):
    g, w = np.polynomial.legendre.leggauss(ng)
    T = []
    for k in range(len(C.br)):
        b = C.br[k]; h = np.diff(b)
        x = (b[:-1, None] + h[:, None] * (g + 1) / 2).ravel()
        ww = (h[:, None] * w / 2).ravel()
        T.append((x, ww, basis(C.K[k], C.p, x), basis(C.K[k], C.p, x, 1)))
    return T


def c0_geometry(C, X, S):
    """C0 DOFs of the bilinear split of the straight polygon X (corner i =
    block i: (v_i, c_i, o, c_(i-1)), c_i on edge i at the half ratio)."""
    n = len(X); o = X.mean(0); g = np.zeros((C.n, 2))
    cut = [X[i] + S[(i - 1) % n] / (S[(i - 1) % n] + S[(i + 1) % n]) * (X[(i + 1) % n] - X[i]) for i in range(n)]
    for i in range(n):
        a0, a1 = C.B[i]                      # a0 along edge i, a1 along edge i-1
        Ka, Kb = C.K[a0], C.K[a1]
        ga = np.array([np.mean(Ka[j + 1:j + C.p + 1]) for j in range(len(Ka) - C.p - 1)]) / Ka[-1]
        gb = np.array([np.mean(Kb[j + 1:j + C.p + 1]) for j in range(len(Kb) - C.p - 1)]) / Kb[-1]
        s, t = ga[:, None, None], gb[None, :, None]
        P = (1 - s) * (1 - t) * X[i] + s * (1 - t) * cut[i] + s * t * o + (1 - s) * t * cut[(i - 1) % n]
        g[C.I[i]] = P
    return g


def assemble(C, T, wfun=None):
    """Parametric mass and stiffness of the C0 DOFs (dense)."""
    M = np.zeros((C.n, C.n)); A = np.zeros((C.n, C.n))
    for i, (a0, a1) in enumerate(C.B):
        x0, w0, N0, D0 = T[a0]; x1, w1, N1, D1 = T[a1]
        I = C.I[i].ravel()
        W = np.outer(w0, w1)
        Mq = np.einsum('xi,xk,xy,yj,yl->ijkl', N0, N0, W, N1, N1, optimize=True).reshape(len(I), -1)
        Aq = (np.einsum('xi,xk,xy,yj,yl->ijkl', D0, D0, W, N1, N1, optimize=True) +
              np.einsum('xi,xk,xy,yj,yl->ijkl', N0, N0, W, D1, D1, optimize=True)).reshape(len(I), -1)
        M[np.ix_(I, I)] += Mq; A[np.ix_(I, I)] += Aq
    return M, A


def harmonic_fit(C, Nb, g, A):
    """Minimise the parametric Dirichlet energy over the space range(Nb)
    with the boundary DOFs (axis index 0 of a block) equal to g."""
    fixed = sorted(set(np.concatenate([np.r_[C.I[i][0, :], C.I[i][:, 0]] for i in range(len(C.B))])))
    Bf = Nb[fixed]
    # y = y0 + Z z with Bf y0 = g, Bf Z = 0
    y0 = np.linalg.lstsq(Bf, g[fixed], rcond=None)[0]
    res = abs(Bf @ y0 - g[fixed]).max()
    Z = nullspace(Bf, Nb.shape[1])
    H = Z.T @ Nb.T @ A @ Nb @ Z
    z = -np.linalg.solve(H, Z.T @ Nb.T @ A @ Nb @ y0) if Z.shape[1] else np.zeros((0, 2))
    return Nb @ (y0 + Z @ z), res


def evaluate(C, T, c):
    """Values and parametric derivatives of the C0 coefficients c per block."""
    out = []
    for i, (a0, a1) in enumerate(C.B):
        x0, w0, N0, D0 = T[a0]; x1, w1, N1, D1 = T[a1]
        ci = c[C.I[i]]
        out.append((np.einsum('xi,ij...,yj->xy...', N0, ci, N1),
                    np.einsum('xi,ij...,yj->xy...', D0, ci, N1),
                    np.einsum('xi,ij...,yj->xy...', N0, ci, D1),
                    np.outer(w0, w1)))
    return out


f = lambda x, y: np.sin(2 * x + 1) * np.cos(3 * y)
fx = lambda x, y: 2 * np.cos(2 * x + 1) * np.cos(3 * y)
fy = lambda x, y: -3 * np.sin(2 * x + 1) * np.sin(3 * y)


def project(C, T, Nb, geo):
    """L2 projection of f on range(Nb) in the physical domain; errors."""
    G = evaluate(C, T, geo)
    J = [gx[..., 0] * gy[..., 1] - gx[..., 1] * gy[..., 0] for (_, gx, gy, _) in G]
    sgn = 1 if np.mean([j.mean() for j in J]) > 0 else -1
    J = [sgn * j for j in J]
    M = np.zeros((C.n, C.n)); F = np.zeros(C.n)
    for i, (a0, a1) in enumerate(C.B):
        x0, w0, N0, D0 = T[a0]; x1, w1, N1, D1 = T[a1]
        I = C.I[i].ravel(); W = G[i][3] * J[i]
        X = G[i][0]
        M[np.ix_(I, I)] += np.einsum('xi,xk,xy,yj,yl->ijkl', N0, N0, W, N1, N1, optimize=True).reshape(len(I), -1)
        F[I] += np.einsum('xi,yj,xy->ij', N0, N1, W * f(X[..., 0], X[..., 1]), optimize=True).ravel()
    y = np.linalg.solve(Nb.T @ M @ Nb, Nb.T @ F)
    u = Nb @ y
    U = evaluate(C, T, u)
    e0 = e1 = 0.0
    for i in range(len(C.B)):
        X, gx, gy, W = G[i]; val, ux, uy, _ = U[i]
        x, yy = X[..., 0], X[..., 1]
        e0 += np.sum(W * J[i] * (val - f(x, yy)) ** 2)
        # physical gradient: [ux uy] = [fx fy] Jac, Jac = [[gx0 gy0],[gx1 gy1]]
        det = gx[..., 0] * gy[..., 1] - gx[..., 1] * gy[..., 0]
        px = (ux * gy[..., 1] - uy * gx[..., 1]) / det
        py = (-ux * gy[..., 0] + uy * gx[..., 0]) / det
        e1 += np.sum(W * J[i] * ((px - fx(x, yy)) ** 2 + (py - fy(x, yy)) ** 2))
    jmin = min(j.min() for j in J); jmax = max(j.max() for j in J)
    return np.sqrt(e0), np.sqrt(e1), jmin / jmax


def study(n, p, levels=(1, 2, 4, 8)):
    s = p + 1
    S = [s] * n
    br0 = [np.arange(s + 1.0) for _ in range(n)]
    tc = [clamp(list(b), p)[s] for b in br0]          # cap: t_c = K[m], m = s
    X = polygon(n)
    variants = {
        'S0 design (cap C0)': lambda m: (lambda f_, j, nr: p - 1 if j < m else 0),
        'S1 C^(p-1) everywhere': lambda m: (lambda f_, j, nr: p - 1),
        'S2 cap C^1': lambda m: (lambda f_, j, nr: p - 1 if j < m else 1),
        'S3 all but centre row': lambda m: (lambda f_, j, nr: p - 1 if j < nr - 1 else 0),
    }
    print(f'\n=== n = {n}, p = {p}, halves {S}, levels {levels}')
    for name, rule in variants.items():
        if p == 2 and name.startswith('S2'):
            print(f'{name}: = S1 for p = 2'); continue
        prev = None; geo_c = None; Cc = None; Nc = None
        line = []
        for r in levels:
            br = [refine(b, s, p, r) for b in br0]
            m = br[0][1]
            C = Cell(ngon(n), [x[0] for x in br], [x[1] for x in br], p)
            D = constraints(C, rule(m))
            Nb = nullspace(D, C.n)
            T = tables(C, p + 3)
            Mp, A = assemble(C, T)
            info = {}
            info['dim'] = Nb.shape[1]
            info['PoU'] = outside(Nb, np.ones((C.n, 1))) < 1e-10
            if geo_c is None:
                g = c0_geometry(C, X, S)
                geo, bres = harmonic_fit(C, Nb, g, A)
                info['bdry'] = bres
                geo_c, Cc, Nc = geo, C, Nb
            else:
                Tcf = transfer(Cc, C)
                geo = Tcf @ geo_c
                info['nested'] = outside(Nb, Tcf @ Nc)
                info['geo in space'] = outside(Nb, geo)
            e0, e1, jr = project(C, T, Nb, geo)
            info['J min/max'] = jr
            rates = '' if prev is None else ' rates L2 %.2f H1 %.2f' % (np.log2(prev[0] / e0), np.log2(prev[1] / e1))
            prev = (e0, e1)
            line.append(f'  r={r}: ' + ', '.join(
                f'{k} {v:.1e}' if isinstance(v, float) else f'{k} {v}' for k, v in info.items())
                + f', L2 {e0:.2e}, H1 {e1:.2e}{rates}')
        print(name)
        print('\n'.join(line), flush=True)


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    ps = [int(x) for x in sys.argv[2:]] or [2, 3]
    for p in ps:
        study(n, p)
