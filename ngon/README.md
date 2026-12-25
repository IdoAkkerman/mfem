# N-gon NURBS patches for MFEM: resume note

Status 2026-12-25: idea assessed, function spaces tested in NumPy, design written.
No C++ written, no PDE solved, no 3D geometry tested.

Start with DESIGN_mfem_ngon_nurbs.md. Next step: 1a (triangle miniapp, Poisson, no library changes).
Steps: 1 triangle, 2 2D n-gon, 3a prism, 3b tetrahedron, 4 other polyhedra; pyramid is separate research.

Tests (NumPy only): `python3 verify_design.py`, `python3 verify_cells.py ngon`,
`python3 verify_cells.py tet`, `python3 triangle_patch_prototype.py`

## Findings

- Triangle halves U,V,W: AB=U|rev(W), BC=V|rev(U), CA=W|rev(V). The cut is fixed by span counts: u=(nAB+nBC-nCA)/2. For an n-gon n_i=s_(i-1)+s_(i+1), unique unless 4 divides n.
- Full C^(p-1) at the centre is impossible for a triangle. With d_i the derivative along cut i, outward from the centre, C1 across cut 1 means d2=-d3 (the s-line enters along cut 3, leaves along cut 2). All three conditions give d_i=0, a singular map. Four quads work; G1 is still possible for three.
- So: C^(p-1) across cuts except a C0 cap at the centre. The cap must keep its parametric size under refinement, or spaces are not nested. Rule: m smooth rows, t_c=knot[m]; inserting xi<t_c gives m+1.
- The geometry map must lie in the smooth space; a bilinear 3-quad split gives a rate of only ~1.7.
- Verified in NumPy: p=1..4 rank, nesting, trace; L2 rates 3.0 (p=2), 4.2 (p=3) on one triangle with equal halves.
- General rule: cells with exactly d edges per corner split into one block per corner, with one independent half knot vector per facet. Tet: 4 hexes, n_ab=x_a+x_b, and its face trace equals the triangle space. Verified in NumPy for n-gons (n=3,5,6,7,8) and tets, p=2,3: rank, nesting. Not tested: 3D geometry, convergence, PDEs.
- Pyramid does not fit: the apex has 4 edges; known all-hex splits need 36 or 44 hexes.
- MFEM (master 4cd8e52): FiniteElementSpace::Conforming() is always true for NURBS, so SetProlongation() is silently ignored.
- Design choice proposed, not yet confirmed by the user: keep clamped quads plus a prolongation matrix P (P^T A P), a list of smooth interfaces, and split neighbouring quads at the cut. This replaced an earlier suggestion to relate edge knot vectors by concatenation.

## Literature

- Closest space: Koh, Toshniwal, Cirak, mixed / blended B-splines, https://arxiv.org/abs/2111.04401 (partly read)
- Smooth at the centre: Toshniwal, Speleers, Hughes 2017 (cubic, D-patch type), CMAME 327, 411-458
- Almost-C1 biquadratic: Takacs, Toshniwal, https://arxiv.org/abs/2201.11491
- CAD: Piegl, Tiller 1999, https://doi.org/10.1007/s003710050163; Hettinga, Kosinka 2020, https://diglib.eg.org/handle/10.2312/stag20201235 (only abstracts/summaries seen)
- Pyramid into hexes: Xiang, Liu (36), https://arxiv.org/abs/1807.09415; Verhetsel, Pellerin, Remacle (44), https://arxiv.org/abs/1806.01022
