# Pyramid study (milestone 6b, NumPy)

`OMP_NUM_THREADS=16 python3 pyramid_study.py` (output: `pyramid_study.out`).

A pyramid over the unit square, apex centred (0.5, 0.5, 0.8) or skewed
(0.2, 0.3, 0.9). The apex has four edges, so the corner construction of
simple polyhedra (one hex per corner) does not apply (design 2.6). Two
candidate constructions, compared on the L2 projection of
f = sin(2x+1) cos(3y) cos(z) and on the Jacobian of the geometry:

**A. Two tetrahedra.** The plane through the apex and the base diagonal
(0, 2) splits the pyramid into two tets, each built as in `TET_STUDY.md`
(4 hex blocks, smooth across the cuts, harmonic fit). 8 blocks; the inner
triangle is a glued face (C0) between the two tets; the base becomes two
triangles. The halves of the two tets agree on the shared triangle by
construction (its three edges determine the three halves x_a, x_b, x_apex
in both tets), so the inner face always glues. (The study projects on each
tet separately; the coupled space is checked in C++.)

**B. Collapsed hexahedron.** One tensor-product patch, x(u,v,w) =
(1-w) Q(u,v) + w a, the top layer of control points merged into one DOF.

| apex | p | A: L2 rates | A: Jacobian min/max (finest) | B: L2 rates | B: Jacobian min/max (finest) |
|---|---|---|---|---|---|
| centred | 2 | 3.05, 3.04, 3.02 | 3.4e-3 | 2.53, 3.06, 3.02 | 1.9e-5 |
| centred | 3 | 3.51, 4.07, 4.03 | 9.5e-4 | 3.51, 4.01, 3.97 | 8.6e-6 |
| skewed | 2 | 3.03, 3.03, 3.03 | 3.4e-3 | 2.52, 3.07, 3.02 | 1.9e-5 |
| skewed | 3 | 3.54, 4.04, 4.01 | 9.5e-4 | 3.45, 3.99, 3.98 | 7.7e-6 |

(A refines x1..x4, B x1, x2, x4, x8 of 2 spans; errors per DOF are
comparable, e.g. p = 2: A 9.7e-6 with 6830 DOFs, B 7.3e-6 with 5509.)

Findings:
- Both reach the optimal L2 rate p+1 for the projection.
- B's map is singular at the apex: det J ~ (1-w)^2, the Jacobian ratio at
  the quadrature points falls like h^2 under refinement (1.3e-3 -> 1.9e-5);
  gradients of the basis are unbounded near the apex. A's ratio settles
  (graded like the tet, see TET_STUDY.md).
- B needs degenerate patches (a collapsed face, merged DOFs) that the new
  core does not have, and its lateral faces are degenerate quadrilaterals
  that cannot meet the sub-quads of a neighbouring tet or prism. A reuses
  the tested tet construction and glues to tets (and prisms' triangles) on
  its lateral faces like a tet.

**Choice: A** (`NGonMeshBuilder::AddPyramid`; two n-gon cells of kind
`NGonKind::Pyramid`, geometry PYRAMID, for one user cell).

**Open question: the base.** The base of A is two triangles (6 sub-quads).
Coupling it to an unsplit quadrilateral face (a hexahedron below the
pyramid, the main use case) by DG needs the overlay of the neighbour's
face parametrization with the sub-quads, which are not rectangles of the
face frame and whose parametrization is not affine in the frame; the
interface cells of nurbs-dg need affinely related, rectangle-aligned pieces.
This is not implemented: the generator refuses a pyramid base shared with a
quadrilateral face, with a message. A base on the boundary, or shared with
the base of another pyramid split along the same diagonal (an octahedron),
works (glued). A conforming or DG base coupling to hexahedra needs further
research (decision 2: "base quad always DG-coupled" is therefore not met).
