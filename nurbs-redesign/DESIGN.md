<!-- Snapshot of the Claude Doc "NURBS redesign for MFEM: design notes" (https://claude.ai/artifact/27AQeUu7c2DhifJiLc4ajw), rev 25, exported 2026-12-22. The doc is the source of truth; refresh this file if the doc changes. -->

# NURBS redesign for MFEM: design notes

2026-12-20 · Ido Akkerman

## Goal and principles

The NURBS code in MFEM is rebuilt as a new, clean core beside the existing classes, aimed at upstream MFEM. The current code carries technical debt: side effects, unclear state, and local fixes by several contributors that partly undo each other. Each change costs more than the last. The new core should make later extensions (nonconforming patches, local refinement) easy and logical.

An in-place refactor is not possible: the new design differs too much. Old and new live side by side until the new one covers what users need.

**Main target: standard examples run on NURBS meshes without NURBS-specific code.** ex1 should run NURBS directly, so `nurbs_ex1` can go; ex3 (H(curl)), ex4 (H(div)), ex5 (mixed) and the parallel versions are the wider acceptance test. The second target is a clean, understandable division into classes.

**Principles:**

1. **One owner per fact.** Everything else is derived and can be rebuilt.
2. **No hidden state.** No mode flags, no objects that must be pointed at an element before use, no data whose meaning depends on its history.
3. **Directions come from the topology.** Every parametric direction and every reversal is derived from vertex numbers in the patch mesh. Nothing about direction is stored separately.
4. **Orientation is applied when data crosses an interface,** never stored in the data. There is no `Flip`.
5. **The discrete space never changes for technical reasons.** Partitioning, assembly paths and views leave the basis untouched.
6. **Plain, explicit code** that a reviewer can follow, documented by a short statement of these principles.

## Four spaces, one mechanism

L2, H1, H(div) and H(curl) are built the same way: a local space per patch, and a rule for stitching patches together. The four spaces differ only in that rule.

| Space | Stitching across a patch interface |
|---|---|
| L2 | None |
| H1 | All face DOFs |
| H(div) | Normal component |
| H(curl) | Tangential components |

H(div) and H(curl) are not restricted in patch topology. The current code assumes that the parametric direction normal to a shared face is the same on both sides. The new design drops that assumption (see Interfaces).

The design is **hybridizable at patch level.** The unstitched space plus an interface operator gives both forms: apply the operator strongly for the conforming space, or weakly with multipliers on patch interfaces for the hybridized form.

## Mesh and space

Mesh elements are knot spans; the patch is a grouping above them. The mesh owns where elements are, the space owns what lives on them, and the dependency runs one way, as everywhere in MFEM: patch topology, mesh, space, grid function. This is what lets standard examples run unchanged.

A knot vector holds two kinds of information with different owners. For {0, 0, 0, 0.5, 0.5, 1, 1, 1} of degree 2, the breakpoints {0, 0.5, 1} define the elements, while the degree and the multiplicity 2 at 0.5 define the basis.

| Information | Owner | MFEM analogue |
|---|---|---|
| Patch topology | Mesh | Element connectivity |
| Breakpoints per knot class | Mesh | The elements themselves |
| Degree and multiplicities | Space (its `NURBSExtension`) | Order of an FE collection |
| Geometry | `Nodes` grid function in a NURBS space | Curved mesh nodes |

**Under discussion: where the breakpoints live.** The sketch below shows option A: the mesh owns breakpoints, the space owns degree and multiplicities, and patches hold derived knot vectors. Option B keeps full knot vectors in the patches, with the `Nodes` extension as the reference the mesh reads its elements from.

| Aspect | A: split | B: conventional |
|---|---|---|
| Source of truth | Breakpoints once per knot class | Copies in every patch of every space, checked |
| Familiarity | New layout, must be argued | Standard NURBS knot vectors, current `.mesh` format |
| Dependency | Mesh, then space | Mesh depends on its `Nodes` space |
| Refinement and partitioning | On mesh data | Through the `Nodes` extension |
| Geometry-respecting spaces | Mesh holds coarse and inserted breakpoints | Extension holds them |

```cpp
class NURBSPatchTopology   // owned by Mesh
{
   Mesh patches;                // coarse patch mesh: connectivity only
   Array<Vector*> breakpoints;  // distinct knot values, one per knot class
};

class NURBSExtension       // owned by the FE space
{
   const NURBSPatchTopology &topo;
   Array<Patch*> patches;       // each owns its KnotVectors
};
```

The extension is a space extension, as in the PR that removed its raw pointer from the mesh. The mesh keeps only plain geometric data, and `IsNURBS()` stays.

**Refinement in MFEM’s usual pattern:**

| Operation | Kind | Who does it |
|---|---|---|
| Insert new knot values | h-refinement | Mesh, per knot class; then `fespace.Update()` and `gf.Update()` transfer exactly, `Nodes` included |
| Degree elevation | p-refinement | Space; the mesh is untouched |
| Raise multiplicity of an existing knot | Continuity change | Space; the elements stay the same |
| Elevate the geometry | Like `SetCurvature` | New `Nodes` space, exact projection |

All spaces on a mesh share its breakpoints, as with any MFEM mesh; they may differ in degree and multiplicity. Refining the geometry along with the solution is exact, so it costs no accuracy.

**Building a space of degree p: geometry-respecting by default.** The new space is the smoothest space that still contains the geometry, built the proper NURBS way: start from the coarse geometry, elevate the degree, then re-insert the refined knots. This needs only, per knot class, the coarse knot vector (degree q, with its multiplicities) and the set of inserted breakpoints. Insertions commute, so no history has to be replayed: the knot vector is written down directly.

| Breakpoint | Multiplicity in the degree-p space |
|---|---|
| End knot | p + 1 |
| Coarse interior knot with multiplicity m | m + (p − q): the geometry’s continuity, creases included |
| Inserted knot | 1: maximally smooth |

Elevation and insertion are exact, so `Nodes` lies in the new space and spaces of different degree are nested; transfer operators follow MFEM’s existing refinement and hierarchy machinery. Knots already present in the mesh file count as coarse: a pre-refined linear mesh gives a space that is only C⁰ at those knots.

The current behaviour stays available as an option: `KnotVector::DegreeElevate` keeps interior multiplicities, giving maximal smoothness at every breakpoint whatever the geometry’s continuity. It was meant for solution spaces on a linear, h-refined mesh, mirroring MFEM’s mesh plus FE collection route. Geometry elevation remains a separate operation that keeps continuity.

**DOF tables, as for standard elements.** The space builds its DOF table from the patch topology (in the role of the mesh) and a patch FE (in the role of the element): DOFs per vertex, edge, face and interior, and a signed permutation per orientation. The layouts mirror H1, Nédélec and Raviart–Thomas:

| Space | Vertex | Edge | Face | Interior |
|---|---|---|---|---|
| H1 | Corner control points | Edge control points | Face control points | The rest |
| H(curl) | None | Tangential | Tangential | The rest |
| H(div) | None | None | Normal | The rest |
| L2 | None | None | None | All |

DOF counts vary from edge to edge with the knot class, which `FiniteElementCollection` does not allow. A small dedicated builder follows the same logic instead. Element DOFs are derived from it: element, then patch and span index, then local tensor indices, then global DOFs.

**Rejected: element = patch.** It keeps the mesh trivial and lets geometry and solution have different knots. But knot insertion becomes an operation inside elements, every element-based tool needs a sub-element view, and MFEM’s element-based partitioning would force whole patches per rank.

## Patch and extension

The patch does everything local; the extension does only what lies between patches. Today the extension holds routines specialized for 1D, 2D and 3D, each a loop over patches with nested loops over knots. In the new design the extension loops over patches and calls the patch, and the patch loops over its own knot vectors.

**The patch is standalone.** It knows nothing about its neighbours. It owns:

- its knot vectors, in its own parametric directions;
- its local tensor-product DOF numbering;
- basis evaluation and local assembly;
- its boundary DOFs per face, edge and vertex;
- the patch-local operators needed for hybridization.

**Class structure:** an abstract `Patch` base class as the interface the extension sees, with explicit `Patch1D`, `Patch2D` and `Patch3D` subclasses using plain nested loops. No “smart” generic loops. The one generic piece is a small utility that applies a 1D operator along direction d of a coefficient tensor. Knot insertion, degree elevation and 1D quadrature steps all reduce to it.

**The extension holds almost nothing:**

| Data | Status |
|---|---|
| The patches | Owned |
| Patch topology: shared faces, edges, vertices, orientations | Referenced from the mesh |
| Knot classes | Derived from topology |
| Global DOF numbering and stitching | Derived and cached |

**The patch as element.** A patch plays the role of an element in two ways: topologically (owner and neighbour of a face, orientation, DOFs per entity) and possibly as a unit of integration. It is not a `FiniteElement`: that interface assumes a small dense element, while a patch has thousands of DOFs with local support. A patch is not a finite element space either: a space is about neighbours, and a patch knows none.

## Knot vectors and orientation

Knot-vector handling is rebuilt around one rule: the vertex numbers of the patch mesh decide every direction. The current mix of edge-to-knot maps, signs and `Flip` calls is replaced, not repaired.

**The rule:**

1. **A patch’s directions come from its vertex order.** On the reference hex, u runs from local vertex 0 to 1, v from 0 to 3, and w from 0 to 4.
2. **Each mesh edge has a fixed direction,** from its lower global vertex number to the higher.
3. **Reversal is a comparison** between the two, computed and never stored.

**Knot classes.** Direction u of a hex patch corresponds to its four parallel edges, which carry the same knot vector. Following parallel edges from patch to patch links edges into chains; each chain is a knot class. Classes are derived from the topology and never stored as the source of truth.

**Storage.** Each patch owns its knot vectors by value, in its own parametric directions. Shared pointers are rejected: a shared mutable vector changes neighbours’ knots without their control points, and a shared immutable one buys nothing because each patch must update its own control points anyway. Knot vectors are tiny, so copies cost nothing.

**Open knot vectors.** A knot vector may be open (unclamped) at either end. A box in a parallel partition has p knots past each cut, and a periodic direction wraps around. Clamping is assumed nowhere; the current `KnotVector::DegreeElevate` assumes it without checking. The periodic C1 boundary conditions now being implemented need the same representation, so the two should share it.

**Refinement.** Inserting new knot values is done by the mesh, per knot class: it loops over the patches in the class and tells each which of its directions to refine and whether it is reversed. Degree elevation is done by the space (see Mesh and space). Coefficients, control points included, live in grid functions and move through transfer operators (see Transfer operators); nothing is changed in place.

**Compatibility check.** A free function compares two knot vectors, taking the orientation into account, without changing either:

```cpp
bool KnotMatch(const KnotVector &k1, int dir1,
               const KnotVector &k2, int dir2);
```

It compares degree, knot count, multiplicities and values, with a fixed relative tolerance. All patches use a fixed parameter domain, checked at construction. On failure, the check reports both vectors with `MFEM_VERIFY`. It runs at construction and after each refinement.

**Existing files.** The current `.mesh` format stores an edge-to-knot-vector map with signs. A reader translates it once into per-patch knot vectors, checks the signs against the topology, and discards them.

## Transfer operators

Knot insertion, degree elevation, coarsening and space construction are all linear maps between nested spline spaces, so they become transfer operators instead of in-place routines on a control net. The Piegl-style algorithms fit the old layout; here the same mathematics produces a matrix, and nothing is modified in place. One operator serves every grid function in the space: geometry, solution and weights.

**Structure.**

- Per direction, a small banded 1D matrix of size n_target × n_source.
- Per patch, the Kronecker product of the 1D matrices, applied with the shared utility for a 1D operator along direction d. No global matrix is built.
- Globally, the patch DOF tables join the pieces. Neighbours compute the same 1D matrix along a shared knot class, so shared DOFs agree.
- In MFEM, a NURBS implementation behind the existing `TransferOperator` interface, so `fespace.Update()`, `gf.Update()` and `FiniteElementSpaceHierarchy` work unchanged.

**One routine for all operations: interpolation at the target space’s collocation points** (Greville or Demko):

```latex
T_{A \to B} = B_B(x_B)^{-1}\, B_A(x_B)
```

B_A(x_B) is space A’s basis evaluated at space B’s points. Only two 1D building blocks are needed: basis evaluation at points and a banded solve.

| Operation | From | To |
|---|---|---|
| Knot insertion (h-refinement) | Coarse | Fine |
| Degree elevation | Low degree | High degree |
| Geometry-respecting space construction | Coarse geometry | New space, in one step |
| Coarsening (knot removal) | Fine | Coarse |
| Degree lowering | High degree | Low degree |

**Fine to coarse.** The transpose is the right restriction for dual quantities: residuals, right-hand sides, and the Galerkin coarse operator Tᵀ A T. It is wrong for coefficients, since Tᵀ T ≠ I. Coefficients need a left inverse R with R T = I:

- **Interpolation at the coarse points** (the routine above): exact for data in the coarse space, the default.
- **L2 projection** R = M_c⁻¹ Tᵀ M_f, with M_c = Tᵀ M_f T: the best approximation for data not in the coarse space. With parametric mass matrices it factors into 1D banded solves per direction.

**Coarsening** splits into choosing the coarse space (remove breakpoints from the set of inserted ones; coarse geometric knots stay by default) and moving the data with R. Knot removal’s tolerance check becomes an optional test of ‖T R u − u‖.

**Rational spaces** need no special transfer. On the default DOFs d (see Rational weights) the transfer is plain T. Classic NURBS coefficients c add two diagonal scalings, c_B = D_wB⁻¹ T D_wA c_A, with w_B = T w_A, exact in the geometry-respecting default.

## Rational weights

The weights belong to the geometry: one scalar grid function, shared by every space. They reach the spaces through the element transformation, never through weights stored in a basis.

**The weight function does not change.** Knot insertion and degree elevation change the weight coefficients, not the weight function W(ξ). Under refinement the coefficients converge to the values of W at the Greville points, so neighbouring weights approach each other; they do not approach 1. A quarter circle with p = 2 and weights (1, √2/2, 1) shows it: inserting ξ = 0.5 gives (1, 0.854, 0.854, 1), and W(0.5) = 0.854.

**One owner.** A scalar grid function in the `Nodes` space holds the weights. Setting it on the mesh checks with `MFEM_VERIFY` that it lives in that space. The homogeneous map (W·x, W) is then one polynomial map in one basis. A separate basis for the weights can be added later as an optional `FiniteElement`, if a use case appears.

**A rational space is a B-spline space divided by W.** The weights only scale individual basis functions, so they do not change the space:

```latex
\operatorname{span}\{N_i w_i / W\} = \operatorname{span}\{N_i\} / W
```

A rational space therefore needs W and ∇W at points, not weight coefficients of its own. What the weights still decide is the meaning of the DOFs:

| DOFs | Field | Needs weights of degree p | Partition of unity in the DOFs |
|---|---|---|---|
| d (default) | u = Σ d_i N_i / W | No | No: a constant c needs d = c·w_p |
| c (classic NURBS) | u = Σ c_i N_i w_i / W | Yes: w_p = T w_geo, d = D_w c | Yes |

In the geometry-respecting default, w_p = T w_geo is exact and stays positive. Under maximal smoothness W may not lie in the space; the space is still defined, but it is not isogeometric.

**Map types.** Every space reaches the rational geometry through its map type. Only H1 uses W directly:

| Space | Map type | Physical field | Weights enter through |
|---|---|---|---|
| H1, isogeometric (default) | `RATIONAL_VALUE` (new) | u = û / W | W, ∇W from the transformation |
| H1, B-spline | `VALUE` | u = û | the geometry only |
| H(curl) | `H_CURL` | u = J⁻ᵀ û | J |
| H(div) | `H_DIV` | u = (1/det J) J û | J, det J |
| L2 | `INTEGRAL` | u = û / det J | det J |

Dividing H(div), H(curl) or L2 by W would break the exact sequence, because the product rule adds a term:

```latex
\nabla\cdot(v/W) = \frac{\nabla\cdot v}{W} - \frac{v\cdot\nabla W}{W^2}
```

The Piola maps commute with the derivatives, so these spaces stay B-splines in the parametric domain.

**Isogeometric condition.** The H1 space reproduces the geometry when W·x lies in the B-spline space. The geometry-respecting default guarantees this.

**The transformation: optional weights in `IsoparametricTransformation`.** It gets one member, filled by `Mesh::GetElementTransformation` together with `PointMat`:

```cpp
Vector weights;   // empty: polynomial map
```

With weights, the point and Jacobian follow from the homogeneous map X̃ = (W·x, W):

```latex
x = \frac{\tilde X_{1..d}}{W}, \qquad J = \frac{\nabla \tilde X_{1..d} - x \otimes \nabla W}{W}
```

The cost for polynomial maps is one predictable branch per call, cheaper than the virtual call around it. A template argument would buy nothing and would split the type that `Mesh` stores. A separate `RationalTransformation` class was rejected for the same reason: as a sibling it changes the concrete members of `Mesh`, and by composition it keeps the element state twice.

The rational branch has to define:

- `OrderJ`, `OrderW` and the other order estimates, which assume a polynomial map and choose quadrature orders;
- whether `GetPointMat` returns Cartesian or homogeneous points, since inverse-map code reads it directly;
- the Hessian, by the second-order quotient rule.

**libCEED and partial assembly.** W and ∇W are quadrature data next to det J. The B-spline basis per extraction class is unchanged, so the grouping still works. A template argument belongs only in those kernels, and only if profiling asks for it.

## Interfaces

Each patch describes only its own faces; the interface holds the relation between the two sides. This reuses the concepts MFEM already applies to Raviart–Thomas and Nédélec elements on unstructured hex meshes.

- **Owner and neighbour.** As with `Elem1` and `Elem2` in a `FaceInfo`, one patch owns each face; the normal points from owner to neighbour.
- **Normal direction.** The local face index tells which of u, v or w is normal on that face, and whether the face is at the low or high end. u on one side may be v on the other.
- **Orientation.** A quad face has 8 orientations: the tangential axes may swap and each may reverse.
- **Signed DOF permutations.** As in `DofOrderForOrientation`, a negative index means a sign flip.

| Space | Matched across a face | Effect of the orientation |
|---|---|---|
| H1 | All face DOFs | Permute and reverse the 2D grid of DOFs |
| H(div) | Normal-component DOFs | Same permutation, plus a sign flip from opposite normals |
| H(curl) | Two tangential families | Permutation; families swap when axes swap; signs for reversals |

In 3D, H(curl) needs the same treatment on edges.

**What must be generalized:**

1. MFEM’s tables assume p × p face DOFs. A patch face has n₁ × n₂, so the permutation is computed from (n₁, n₂, orientation), not looked up.
2. Reversed tangential directions also reverse knot vectors; `KnotMatch` handles this.
3. Each patch’s (u, v, w) must map to the reference hex face frame consistently, with a unit test per face and orientation.

The permutation function and `KnotMatch` are the first pieces to write and test: everything else relies on them.

## Views, quadrature and libCEED

Assembly stays element-based by default: one element per nonzero knot span, with a fixed quadrature rule per element. Patch-level assembly is an option, not the priority.

**Two views of the same data.** The element view and the patch view are both read-only and derived from the same patches, so they cannot disagree: same DOFs, same numbering, same vectors. The view is chosen per form, like `AssemblyLevel`, never through a global mode on the mesh or space. Integrators without a patch version run through the element view, and the element view serves as the reference for testing patch integrators.

**Quadrature (research topic).** The aim is new rules with a similar number of points per knot span, at the same locations in every element, but cheaper than Gauss. Two directions:

1. **Fixed points, weights per element.** With the points fixed, exact weights follow from a linear problem. Sum factorization still works.
2. **Fixed points and fixed weights.** Simplest, but usually only approximately exact; needs an error and stability analysis, since under-integration can create spurious zero-energy modes.

Direction 1 is the safer target. When rules differ between the two views, the two assembly paths give different matrices; the quadrature choice must be visible in the interface.

**libCEED.** Fixed points per element match libCEED’s tensor-product bases. The B-spline basis differs per element, near patch boundaries and on non-uniform knots. MFEM’s libCEED integration groups elements with the same basis into separate operators joined in a composite operator (for mixed meshes and variable order). Adding an extraction class to that grouping key would bring NURBS in: for uniform knots there are about 2p+1 distinct 1D extraction matrices per direction. NURBS weights are handled at quadrature points.

## Parallel partitioning

Patches are partitioned by splitting their knot vectors: each knot vector is cut into ranges of knot spans, and a box is one range per direction. A 3D patch split 4 × 4 × 2 gives 32 boxes, a Cartesian grid of ranks over the patch. Small patches can stay whole on one rank.

**The space is never changed.** Cuts fall only on existing knots; no knots are inserted and no multiplicities change. One rank or a thousand give the same discrete problem. Repeating knots to make cuts into ordinary interfaces is ruled out.

**Shared DOFs form a band.** Because the basis keeps full C^(p−1) continuity across a cut, basis functions straddle it: p of them per cut in 1D, for example 3 for cubics. Ranks share a layer p DOFs wide, not one face layer as in standard MFEM.

**The serial extension is the local piece.** `ParNURBSExtension` derives from `NURBSExtension`, as `ParMesh` and `ParFiniteElementSpace` derive from their serial classes. Its base holds only the rank’s boxes, each as an ordinary patch, and knows nothing about other ranks. The parallel class adds only what crosses ranks: the shared DOF groups at cuts, the global numbering and collective refinement. No serial routine is duplicated with ownership logic. The partition state in today’s serial class, the arrays of active elements, vertices and DOFs, goes.

**A box is a patch with open knot vectors.** Its knot vector is the global slice plus p knots past each cut, so every basis function that reaches into the box is complete. The serial code assembles it like any other patch.

**Cuts, periodic seams and patch interfaces.** Cuts and periodic seams are one mechanism: an open knot vector and a band of p identified DOFs. Only patch interfaces differ.

|  | Cut (parallel) | Periodic seam | Patch interface |
|---|---|---|---|
| Continuity | C^(p−1) | C^(p−1), or C1 and up | C⁰ |
| Knot vector at the seam | Open, p knots past the cut | Open, wrapping around | Clamped |
| Identified DOFs | Band of p | Band of p | One layer, with orientation |

**Refinement in parallel.** Knot insertion and degree elevation run only in serial today. With transfer operators, each rank builds the 1D operator of every knot class it touches and keeps the rows for its box; this is cheap and needs no communication. Applying the operator should need no data beyond the existing band; box corners in 2D and 3D still need checking. The ranks only have to agree on the new knot values, a small collective exchange.

| Option | Verdict |
|---|---|
| Whole patches per rank | Poor balance; impossible with fewer patches than ranks |
| Knot-span elements per rank (current) | Loses all patch structure |
| Boxes of knot spans | Chosen: keeps the tensor structure, balances well |

**Fit with Kronecker products.** With a patch matrix as a Kronecker product (or a sum of them), each 1D factor is banded. Partitioning knot vectors partitions the 1D factors into row blocks; applying the operator needs a halo of p rows per direction, the same band as above. This connects to the separate Kronecker-product project.

If the cuts in a knot vector are the same for all patches in its knot class, box boundaries line up across patch interfaces too.

## NURBS submesh

`SubMesh` applied to a NURBS mesh returns a NURBS mesh, through the existing interface. The main use is a space on part of the boundary, for example for Lagrange multipliers:

```cpp
SubMesh surface = SubMesh::CreateFromBoundary(mesh, bdr_attributes);
NURBSFECollection fec(order);
FiniteElementSpace multiplier_space(&surface, &fec);
```

**Today this does not work.** [`SubMesh`](https://github.com/mfem/mfem/blob/master/mesh/submesh/submesh.cpp) has no NURBS branch. It builds a nodal `Nodes` space with `SetCurvature` and copies the parent’s control points into it as if they were nodal values, so for p > 1 the geometry is wrong. The result also has no `NURBSExtension`, so a NURBS space on it is refused. This was read in the source of MFEM master, not run.

**Structure: follow `NCSubMesh`.** For nonconforming meshes, `SubMesh` keeps its public interface and uses an internal [`NCSubMesh`](https://github.com/mfem/mfem/blob/master/mesh/submesh/ncsubmesh.hpp), derived from `NCMesh`. NURBS gets the same: an internal `NURBSSubMesh`, derived from `NURBSExtension`, that only `SubMesh` uses. It adds the map from its patches to the parent’s patches or boundary patches.

**Construction selects whole patches:**

1. Apply the ordinary `SubMesh` to the patch mesh, with the same attributes. This gives the surface patches and the vertex, edge and orientation maps to the parent.
2. Give each surface patch the two tangential knot vectors of its parent face (one in 2D). Directions follow from the vertex numbers as everywhere else; `KnotMatch` checks the result against the parent.
3. Generate the elements from the knot spans. Each one is exactly one parent boundary element, which fills the usual parent element map.
4. Build the `Nodes` space and copy the control points and weights from the parent.

Step 1 works because boundary attributes in a NURBS mesh belong to boundary patches. An attribute changed on a single element would break this, so it is checked with `MFEM_VERIFY`. `CreateFromDomain` follows the same steps with volume patches.

**The geometry is exact.** Patches are clamped at a physical boundary, so the surface is described by the one layer of control points and weights on the face. No interpolation is needed.

**Transfer stays a signed DOF copy,** as in the current `TransferMap`. A surface space with the same degree and multiplicities as the parent space is its trace:

| Parent space | Trace on the surface | DOFs copied |
|---|---|---|
| H1 | H1 | Face layer |
| H(curl) | H(curl) | Tangential DOFs, with signs |
| H(div) | L2 (`INTEGRAL`) | Normal DOFs, with signs |
| L2 | None | Not supported |

**Lagrange multipliers.** The multiplier space may have another degree than the trace. The coupling matrix is B = M S, where S copies parent DOFs to the trace space on the submesh, and M is a standard mixed mass matrix between trace and multiplier. Both spaces live on the same elements, so M needs no special quadrature.

The degree matters for stability. For a primal space of degree p, [Brivadis, Buffa, Wohlmuth and Wunderlich](https://arxiv.org/abs/1407.8313) present two stable choices for isogeometric mortar methods: multipliers of degree p with a modification at cross points, or of degree p − 2 without one.

**In parallel** the submesh keeps the parent’s distribution, as `ParSubMesh` does. The surface part of a box is a box one dimension lower, with the same cuts and open knot vectors. A rank can hold DOFs on the surface without owning a surface element, so copying back to the parent needs communication, as it does today.

**Refinement.** A submesh is a snapshot: after refining the parent, create it again.

## Open questions

**For the next sessions:**

- Where the breakpoints live: option A (mesh) or option B (patches, with the `Nodes` extension as reference). See Mesh and space.
- Knot insertion and degree elevation: the detailed design, now split between mesh (new knot values) and space (degree, multiplicity).
- Rational weights, the code checks: which `Mesh` members and interfaces need the concrete `IsoparametricTransformation`; how `OrderJ` and `OrderW` should estimate quadrature orders for a rational map; d or classic c as the default DOFs. See Rational weights.
- Confirm in the source what the order-changing `NURBSExtension` constructor and mesh-level `DegreeElevate` do to multiplicities; only `KnotVector::DegreeElevate` was checked line by line.
- Parallel: does applying a transfer operator at box corners in 2D and 3D need data beyond the band? How do the identified DOFs at cuts and seams map onto MFEM’s `GroupTopology` and P matrix?
- Patch FE: the `Patch` class itself, or a separate small object describing only the DOF layout?
- Choosing the order in ex1: keep an explicit NURBS branch, or a way to ask for the mesh’s natural space at order p?

**Also open:**

- Hybridization: only as a solver technique, or also the route to nonconforming patches?
- Is the normal-direction assumption baked into the `.mesh` format, or only into the stitching code?
- libCEED: can the grouping key in MFEM’s mixed operator take an extraction class, and does the libCEED path reject NURBS meshes today?
- Which features of `nurbs_ex1` must the new design absorb, and which move to a miniapp (patch assembly, weakly imposed Dirichlet conditions)?
- Partial assembly (`-pa`) on NURBS: a later goal, through extraction classes.
- NURBS submesh: should the library offer the cross-point modification for multipliers of degree p, or leave it to the application? Must a submesh follow refinement of its parent?
