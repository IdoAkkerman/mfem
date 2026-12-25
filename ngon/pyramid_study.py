"""Pyramid study (milestone 6b, NumPy only): two constructions of a NURBS
pyramid compared on the L2 projection of a smooth function and on the
Jacobian of the geometry map.

Usage: OMP_NUM_THREADS=16 python3 pyramid_study.py [quick]

A. Two tetrahedra: the plane through the apex and the base diagonal (0, 2)
   splits the pyramid into two tets, each built as in tet_study.py (four hex
   blocks, smooth across the cuts, geometry fitted faces first, then the
   interior). The two tets share a triangle (C0, glued, as two cells of a
   tet mesh); the base becomes two triangles. The pyramid's base is DG
   coupled to its neighbour in any case (decision 3), so its split costs
   nothing there. Edge rule: that of the two tets (n_ab = x_a + x_b per tet,
   the diagonal edge shared).
   Here each tet is projected on separately (the broken space; the C0
   coupling along the shared triangle does not change the order, and the
   C++ tests check the coupled space).

B. Collapsed hexahedron: one tensor-product patch on [0,1]^3 with
   x(u, v, w) = (1 - w) Q(u, v) + w a (Q the bilinear base, a the apex), the
   control points of the top layer merged into one DOF (H1 conforming). The
   map is singular at the apex: det J ~ (1 - w)^2.

Printed: smooth DOFs, L2 errors and rates on uniform refinement, Jacobian
min and min/max at the quadrature points (A: per tet, the worst).
"""
import sys
import itertools
import numpy as np
from triangle_patch_prototype import basis, clamp
from verify_design import refine
from verify_cells import Cell, simplex
import tet_study as ts

BASE = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0],
                 [0.0, 1.0, 0.0]])
APEX = {'centred': np.array([0.5, 0.5, 0.8]),
        'skewed': np.array([0.2, 0.3, 0.9])}


def option_a(apex, p, h, factors):
    """Two tets; h: the 4 halves of each tet (the same for both)."""
    tets = [np.vstack([BASE[[0, 1, 2]], apex]), np.vstack([BASE[[0, 2, 3]], apex])]
    topo = simplex(3)
    br = [np.arange(k + 1.0) for k in h]
    res = []
    for T in tets:
        ts.V = T
        C = Cell(topo, br, list(h), p)
        g, r, _ = ts.fit(C)
        rows = []
        for fct in factors:
            rr = [refine(b, k, p, fct) for b, k in zip(br, h)]
            F = Cell(topo, [x[0] for x in rr], [x[1] for x in rr], p)
            e, jr, jm = ts.project(C, g, F)
            rows.append((F.P.shape[1], e, jr, jm))
        res.append(rows)
    print(f'A. two tets, p={p}, halves {tuple(h)} per tet')
    prev = None
    for i, fct in enumerate(factors):
        nd = res[0][i][0] + res[1][i][0]
        e = np.hypot(res[0][i][1], res[1][i][1])
        jr = min(res[0][i][2], res[1][i][2])
        jm = min(res[0][i][3], res[1][i][3])
        line = f'  refine x{fct}: smooth dofs {nd:6d} (2 tets) L2 {e:.3e}'
        if prev is not None:
            line += f'  rate {np.log(prev[0] / e) / np.log(fct / prev[1]):.2f}'
        line += f'  Jacobian min {jm:.3e} min/max {jr:.3e}'
        print(line, flush=True)
        prev = (e, fct)


def option_b(apex, p, n0, factors):
    """Collapsed hex, uniform knots with n0 * factor spans per direction."""
    print(f'B. collapsed hexahedron, p={p}, {n0} spans per direction')
    prev = None
    nq = p + 2
    for fct in factors:
        n = n0 * fct
        K = clamp(np.linspace(0.0, 1.0, n + 1), p)
        nb = n + p
        xg, wg = np.polynomial.legendre.leggauss(nq)
        br = np.linspace(0.0, 1.0, n + 1)
        x = np.concatenate([0.5 * (b - a) * xg + 0.5 * (b + a) for a, b in zip(br[:-1], br[1:])])
        w = np.concatenate([0.5 * (b - a) * wg for a, b in zip(br[:-1], br[1:])])
        N = basis(K, p, x)
        U, Vv, W = np.meshgrid(x, x, x, indexing='ij')
        Q = (np.einsum('xy,d->xyd', (1 - U[..., 0]) * (1 - Vv[..., 0]), BASE[0])
             + np.einsum('xy,d->xyd', U[..., 0] * (1 - Vv[..., 0]), BASE[1])
             + np.einsum('xy,d->xyd', U[..., 0] * Vv[..., 0], BASE[2])
             + np.einsum('xy,d->xyd', (1 - U[..., 0]) * Vv[..., 0], BASE[3]))
        X = (1 - W[..., None]) * Q[:, :, None, :] + W[..., None] * apex
        Qu = (1 - Vv[..., 0])[..., None] * (BASE[1] - BASE[0]) + Vv[..., 0][..., None] * (BASE[2] - BASE[3])
        Qv = (1 - U[..., 0])[..., None] * (BASE[3] - BASE[0]) + U[..., 0][..., None] * (BASE[2] - BASE[1])
        J = np.stack([(1 - W[..., None]) * Qu[:, :, None, :],
                      (1 - W[..., None]) * Qv[:, :, None, :],
                      apex - Q[:, :, None, :] + 0 * W[..., None]], -1)
        det = np.linalg.det(J)
        Wt = np.einsum('x,y,z->xyz', w, w, w) * det
        fx = ts.f(X)
        # DOFs: (i, j, k) with k < nb - 1, and the apex
        nd = nb * nb * (nb - 1) + 1
        idx = np.zeros((nb, nb, nb), dtype=int)
        idx[:, :, :nb - 1] = np.arange(nb * nb * (nb - 1)).reshape(nb, nb, nb - 1)
        idx[:, :, nb - 1] = nd - 1
        # mass by quadrature, span by span (dense, small)
        M = np.zeros((nd, nd))
        rhs = np.zeros(nd)
        for e in itertools.product(range(n), repeat=3):
            q = [slice(e[t] * nq, (e[t] + 1) * nq) for t in range(3)]
            b = [slice(e[t], e[t] + p + 1) for t in range(3)]
            n0_, n1_, n2_ = N[q[0], b[0]], N[q[1], b[1]], N[q[2], b[2]]
            We = Wt[q[0], q[1], q[2]]
            Me = np.einsum('xi,yj,zk,xyz,xl,ym,zn->ijklmn', n0_, n1_, n2_, We, n0_, n1_, n2_,
                           optimize=True).reshape((p + 1) ** 3, -1)
            fe = np.einsum('xi,yj,zk,xyz->ijk', n0_, n1_, n2_, We * fx[q[0], q[1], q[2]],
                           optimize=True).ravel()
            ii = idx[b[0], b[1], b[2]].ravel()
            np.add.at(M, (ii[:, None], ii[None, :]), Me)
            np.add.at(rhs, ii, fe)
        y = np.linalg.solve(M, rhs)
        uh = np.einsum('xi,yj,zk,ijk->xyz', N, N, N, y[idx], optimize=True)
        err = np.sqrt(np.sum(Wt * (uh - fx) ** 2))
        line = f'  refine x{fct}: dofs {nd:6d}  L2 {err:.3e}'
        if prev is not None:
            line += f'  rate {np.log(prev[0] / err) / np.log(fct / prev[1]):.2f}'
        line += f'  Jacobian min {det.min():.3e} min/max {det.min() / det.max():.3e}'
        print(line, flush=True)
        prev = (err, fct)


if __name__ == '__main__':
    quick = len(sys.argv) > 1 and sys.argv[1] == 'quick'
    fa = (1, 2) if quick else (1, 2, 3, 4)
    fb = (1, 2) if quick else (1, 2, 4, 8)
    for name, a in APEX.items():
        print(f'== apex {name} {a}')
        for p in ((2,) if quick else (2, 3)):
            option_a(a, p, (2, 2, 2, 2), fa)
            option_b(a, p, 2, fb)
