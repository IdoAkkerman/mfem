# Tetrahedron study (milestone 5, NumPy)

`OMP_NUM_THREADS=16 python3 tet_study.py` (output: `tet_study.out`).

One tetrahedron (corners (0,0,0), (1.2,0,0), (0.3,1,0), (0.4,0.3,1.1)) split
into 4 hexes, one per corner (`verify_cells.simplex(3)`: block a carries the
halves X_b, b != a, along the edges a -> b; one half per face, x_a for the
face opposite a, edge ab = X_b | rev(X_a)). Cap: the design rule (m = the
coarse spans of a half), uniform knots (no cap grading).

Geometry, fitted on the coarse level in the smooth space ("faces first, then
interiors", as planned for the C++ generator):
1. C0 trilinear split (edge cuts at the half ratio, face centroids,
   centroid) at the Greville points: gives the (straight) edges exactly;
2. faces: minimise the sum of the parametric 2D Dirichlet energies of the
   12 boundary block faces, edges fixed: the faces stay planar (face DOFs
   within 1e-14 of the face planes);
3. interior: minimise the parametric 3D Dirichlet energy, faces fixed.

Then the L2 projection of f = sin(2x+1) cos(3y) cos(z) on refined spaces
(knot insertion x f in every span, geometry evaluated with the coarse basis:
the spaces are nested).

| p | halves | L2 rates (refinements) | Jacobian min/max (finest) | C0 split min/max |
|---|---|---|---|---|
| 2 | (2,2,2,2) | 2.94, 3.03, 3.01, 3.01 | 3.2e-3 | 8.8e-2 |
| 2 | (3,2,1,2) | 2.98, 3.03, 3.00 | 1.6e-3 | **-7.7e-3 (folded)** |
| 3 | (3,3,3,3) | 3.83, 4.07 | 5.7e-4 | 8.0e-2 |
| 3 | (2,3,2,3) | 3.69, 4.04 | 5.6e-4 | 5.6e-2 |

Findings:
- Optimal L2 rates (p+1) for one tet, equal and unequal halves.
- The fitted map has a positive Jacobian in all cases, also where the C0
  trilinear split of the unequal halves folds (so the harmonic fit, not the
  split, is the geometry to use, as in 2D).
- The Jacobian is strongly graded: min/max 1e-3 .. 6e-3 (the trilinear split
  has 5e-2 .. 9e-2). Accepted for now (the errors equal those of the C0
  space on the same geometry); recorded as an open point (design open
  question 1: interior control points).
- The smooth space and the C0 space give the same errors here (projection
  of a smooth function): smoothness across the cuts costs no accuracy.

Decision: implement the C++ generator with this construction (faces first,
then interiors, both harmonic in the smooth space).
