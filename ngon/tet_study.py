"""Tetrahedron study (milestone 5, NumPy only): one tet split into 4 hexes
(verify_cells.simplex(3)), geometry fitted in the smooth space, Jacobian,
L2 convergence of the L2 projection of a smooth function.

Usage: OMP_NUM_THREADS=16 python3 tet_study.py [quick]

Geometry (ngon/IMPLEMENTATION.md, section 5, "3D: faces first, then
interiors"):
  1. the C0 trilinear split of the tet (corner, edge cuts, face centroids,
     centroid) at the Greville points gives the edge DOFs exactly (the edges
     are straight);
  2. faces: minimise the sum of the parametric 2D Dirichlet energies of the
     12 block faces on the tet boundary over the smooth space, edges fixed
     (the faces stay planar: every coordinate along the face normal is
     harmonic with constant boundary values);
  3. interior: minimise the parametric 3D Dirichlet energy, all boundary
     DOFs fixed.
The geometry is fitted on the coarse level and evaluated with the coarse
basis on the refined levels (the spaces are nested, verify_cells.py).
Cap: design rule m = number of spans of the coarse half, refined with
verify_design.refine (equal to the C++ transfer-based rule for p = q).
"""
import sys
import itertools
import numpy as np
from triangle_patch_prototype import basis, clamp
from verify_design import refine
from verify_cells import Cell, simplex

V = np.array([[0.0, 0.0, 0.0], [1.2, 0.0, 0.0], [0.3, 1.0, 0.0],
              [0.4, 0.3, 1.1]])


def f(X):
    return np.sin(2 * X[..., 0] + 1) * np.cos(3 * X[..., 1]) * np.cos(X[..., 2])


def greville(K, p):
    return np.array([np.mean(K[j + 1:j + p + 1]) for j in range(len(K) - p - 1)])


def corner_points(C):
    """P(a, S): the trilinear split's corner points of block a, S = set of
    axes at 1 (edge cuts, face centroids, centroid)."""
    L = [b[-1] for b in C.br]
    cen = V.mean(0)

    def P(a, S):
        S = tuple(sorted(S))
        if len(S) == 0:
            return V[a]
        if len(S) == 1:
            x = S[0]
            return V[a] + L[x] / (L[x] + L[a]) * (V[x] - V[a])
        if len(S) == 2:
            return V[[a, S[0], S[1]]].mean(0)
        return cen
    return P


def c0_geometry(C):
    """Trilinear split at the Greville points (C0 coefficients)."""
    g = np.zeros((C.n, 3))
    P = corner_points(C)
    for a, ax in enumerate(C.B):
        s = [greville(C.K[k], C.p) / C.br[k][-1] for k in ax]
        S0, S1, S2 = np.meshgrid(*s, indexing='ij')
        x = np.zeros(S0.shape + (3,))
        for bits in itertools.product((0, 1), repeat=3):
            w = np.ones_like(S0)
            for t, (b, Sk) in enumerate(zip(bits, (S0, S1, S2))):
                w = w * (Sk if b else 1 - Sk)
            x += w[..., None] * P(a, [ax[t] for t in range(3) if bits[t]])
        g[C.I[a]] = x
    return g


def mats1d(K, p):
    """Parametric 1D mass and stiffness (Gauss, exact)."""
    br = np.unique(K)
    xg, wg = np.polynomial.legendre.leggauss(p + 1)
    x = np.concatenate([0.5 * (h - l) * xg + 0.5 * (h + l) for l, h in zip(br[:-1], br[1:])])
    w = np.concatenate([0.5 * (h - l) * wg for l, h in zip(br[:-1], br[1:])])
    N, D = basis(K, p, x), basis(K, p, x, 1)
    return (N.T * w) @ N, (D.T * w) @ D


def energies(C):
    """3D parametric stiffness of the C0 DOFs, and the 2D stiffness of the
    boundary faces (axis index 0)."""
    M1, K1 = zip(*[mats1d(K, C.p) for K in C.K])
    A3 = np.zeros((C.n, C.n))
    A2 = np.zeros((C.n, C.n))
    for a, ax in enumerate(C.B):
        I = C.I[a]
        Ms = [M1[k] for k in ax]
        Ks = [K1[k] for k in ax]
        A = (np.kron(np.kron(Ks[0], Ms[1]), Ms[2]) + np.kron(np.kron(Ms[0], Ks[1]), Ms[2])
             + np.kron(np.kron(Ms[0], Ms[1]), Ks[2]))
        idx = I.ravel()
        A3[np.ix_(idx, idx)] += A
        for z in range(3):            # face: axis z at index 0
            o = [t for t in range(3) if t != z]
            F = np.take(I, 0, axis=z)
            Af = np.kron(Ks[o[0]], Ms[o[1]]) + np.kron(Ms[o[0]], Ks[o[1]])
            fi = F.ravel()
            A2[np.ix_(fi, fi)] += Af
    return A3, A2


def nullspace(B, tol=1e-10):
    u, s, vt = np.linalg.svd(B)
    r = int((s > tol * s.max()).sum()) if s.size else 0
    return vt[r:].T


def fit(C):
    g0 = c0_geometry(C)
    A3, A2 = energies(C)
    P = C.P
    edge, face = set(), set()
    for a in range(4):
        I = C.I[a]
        for idx in np.ndindex(I.shape):
            z = sum(i == 0 for i in idx)
            if z >= 1:
                face.add(I[idx])
            if z >= 2:
                edge.add(I[idx])
    edge, face = sorted(edge), sorted(face)

    def constrained_min(A, fixed, val):
        Bf = P[fixed]
        y0 = np.linalg.lstsq(Bf, val, rcond=None)[0]
        res = abs(Bf @ y0 - val).max()
        Z = nullspace(Bf)
        H = Z.T @ P.T @ A @ P @ Z
        rhs = -Z.T @ P.T @ A @ P @ y0
        z = np.linalg.lstsq(H, rhs, rcond=None)[0]
        return P @ (y0 + Z @ z), res

    g1, r1 = constrained_min(A2, edge, g0[edge])
    g2, r2 = constrained_min(A3, face, g1[face])
    return g2, max(r1, r2), g0


def gauss_tables(K, Kc, p, nq):
    br = np.unique(K)
    xg, wg = np.polynomial.legendre.leggauss(nq)
    x = np.concatenate([0.5 * (h - l) * xg + 0.5 * (h + l) for l, h in zip(br[:-1], br[1:])])
    w = np.concatenate([0.5 * (h - l) * wg for l, h in zip(br[:-1], br[1:])])
    return basis(K, p, x), w, basis(Kc, p, x), basis(Kc, p, x, 1)


def project(Cc, gc, F, smooth=True):
    """L2 projection of f on the fine space F (smooth, or the C0 space);
    returns the L2 error and the Jacobian min/max (geometry: coarse gc)."""
    p = F.p
    nq = p + 2
    n = F.n
    M = np.zeros((n, n))
    rhs = np.zeros(n)
    Jmin, Jmax = np.inf, -np.inf
    store = []
    for a, ax in enumerate(F.B):
        T = [gauss_tables(F.K[k], Cc.K[k], p, nq) for k in ax]
        G = gc[Cc.I[a]]                                   # (n0, n1, n2, 3)
        (N0, w0, C0, D0), (N1, w1, C1, D1), (N2, w2, C2, D2) = T
        X = np.einsum('xi,yj,zk,ijkd->xyzd', C0, C1, C2, G, optimize=True)
        J = np.stack([np.einsum('xi,yj,zk,ijkd->xyzd', D0, C1, C2, G, optimize=True),
                      np.einsum('xi,yj,zk,ijkd->xyzd', C0, D1, C2, G, optimize=True),
                      np.einsum('xi,yj,zk,ijkd->xyzd', C0, C1, D2, G, optimize=True)], -1)
        det = np.linalg.det(J)
        # the block's axes (sorted facet ids) may be left-handed: orientation
        # sign of the block; a sign change inside a block is a fold
        det = det * np.sign(det.mean())
        Jmin, Jmax = min(Jmin, det.min()), max(Jmax, det.max())
        W = np.einsum('x,y,z->xyz', w0, w1, w2) * det
        fx = f(X)
        I = F.I[a]
        ns = [len(np.unique(F.K[k])) - 1 for k in ax]
        for e in itertools.product(*[range(s) for s in ns]):
            q = [slice(e[t] * nq, (e[t] + 1) * nq) for t in range(3)]
            b = [slice(e[t], e[t] + p + 1) for t in range(3)]
            n0, n1, n2 = N0[q[0], b[0]], N1[q[1], b[1]], N2[q[2], b[2]]
            We = W[q[0], q[1], q[2]]
            Me = np.einsum('xi,yj,zk,xyz,xl,ym,zn->ijklmn', n0, n1, n2, We, n0, n1, n2,
                           optimize=True).reshape((p + 1) ** 3, -1)
            fe = np.einsum('xi,yj,zk,xyz->ijk', n0, n1, n2, We * fx[q[0], q[1], q[2]],
                           optimize=True).ravel()
            idx = I[b[0], b[1], b[2]].ravel()
            M[np.ix_(idx, idx)] += Me
            np.add.at(rhs, idx, fe)
        store.append((N0, N1, N2, W, fx, I))
    P = F.P if smooth else np.eye(n)
    y = np.linalg.solve(P.T @ M @ P, P.T @ rhs)
    u = P @ y
    err = 0.0
    for N0, N1, N2, W, fx, I in store:
        uh = np.einsum('xi,yj,zk,ijk->xyz', N0, N1, N2, u[I], optimize=True)
        err += np.sum(W * (uh - fx) ** 2)
    return np.sqrt(err), Jmin / Jmax, Jmin


def study(p, h, factors, c0=False):
    topo = simplex(3)
    br = [np.arange(k + 1.0) for k in h]
    C = Cell(topo, br, list(h), p)
    g, res, g0 = fit(C)
    # the fitted geometry: edges reproduced, faces planar
    face_dev = 0.0
    for a, ax in enumerate(C.B):
        for z in range(3):
            opp = ax[z]                      # face (axis z at 0) is opposite corner opp
            others = [k for k in range(4) if k != opp]
            nrm = np.cross(V[others[1]] - V[others[0]], V[others[2]] - V[others[0]])
            nrm /= np.linalg.norm(nrm)
            F = np.take(C.I[a], 0, axis=z).ravel()
            face_dev = max(face_dev, abs((g[F] - V[others[0]]) @ nrm).max())
    print(f'p={p} halves={tuple(h)} coarse smooth dofs {C.P.shape[1]}, fit residual '
          f'{res:.1e}, max distance of face DOFs from the face planes {face_dev:.1e}')
    # reference: the Jacobian of the C0 trilinear split itself
    _, jr0, _ = project(C, g0, C, smooth=False)
    print(f'  Jacobian min/max of the C0 trilinear split: {jr0:.3e}')
    prev = None
    for fct in factors:
        r = [refine(b, k, p, fct) for b, k in zip(br, h)]
        F = Cell(topo, [x[0] for x in r], [x[1] for x in r], p)
        e, jr, jm = project(C, g, F)
        line = f'  refine x{fct}: smooth dofs {F.P.shape[1]:6d}  L2 {e:.3e}'
        if prev is not None:
            line += f'  rate {np.log(prev[0] / e) / np.log(fct / prev[1]):.2f}'
        line += f'  Jacobian min {jm:.3e} min/max {jr:.3e}'
        if c0:
            e0, _, _ = project(C, g, F, smooth=False)
            line += f'  (C0 space: L2 {e0:.3e})'
        print(line, flush=True)
        prev = (e, fct)


if __name__ == '__main__':
    quick = len(sys.argv) > 1 and sys.argv[1] == 'quick'
    if quick:
        study(2, (2, 2, 2, 2), (1, 2, 3))
    else:
        study(2, (2, 2, 2, 2), (1, 2, 3, 4, 5), c0=True)
        study(2, (3, 2, 1, 2), (1, 2, 3, 4))
        study(3, (3, 3, 3, 3), (1, 2, 3), c0=True)
        study(3, (2, 3, 2, 3), (1, 2, 3))
