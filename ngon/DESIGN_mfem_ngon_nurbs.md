# Triangular and n-gon NURBS patches in MFEM: design

Status: proposal, 2026-12-24. MFEM source read at master `4cd8e52`. No C++ has been compiled.
"Verified" below means checked in NumPy with `verify_design.py`, `verify_cells.py` or
`triangle_patch_prototype.py`.

## 1. Summary

- An n-gon patch is stored as **n ordinary clamped quad patches**. `KnotVector`, element
  evaluation and patch refinement stay as they are.
- Smoothness across the cuts is imposed by a sparse **prolongation matrix P** (smooth DOFs to
  ordinary C0 DOFs). The system solved is `P^T A P`.
- The only new mesh data is a list of **smooth interfaces**: patch-topology edges across which the
  space is C^k instead of C0. "Triangle" exists only in the mesh generator.
- Quad patches next to a cut edge are **split at the same knot** and made smooth again by the same
  mechanism. This avoids a new "edge = half + half" relation between knot vectors.
- Near the centre of an n-gon the space is C0 in a cap of fixed parametric size.

Scope of the first step: 2D patches (planar or surface), serial, scalar or vector H1. For
second-order PDEs. Other cell shapes follow in the steps of section 6.
Not suitable as is for problems needing H2 conformity (Kirchhoff-Love, Cahn-Hilliard).

## 2. Mathematics

### 2.1 Halves and cuts

Each half knot vector runs from the boundary (index 0) to the cut. For a triangle ABC with halves
U, V, W:

    AB = U | rev(W)      BC = V | rev(U)      CA = W | rev(V)
    quads:  A = U x V    B = W x V            C = U x W

Halves must match in actual knot values (matching up to a scale factor would suffice
mathematically; version 1 does not support it).

For an n-gon with spoke i running from the centre to edge i, and s_i the spans along spoke i:

    n_i = s_(i-1) + s_(i+1)

The solution is unique unless n is a multiple of 4. The generator solves this and rejects
non-integer s_i or s_i < 1. For a triangle: even total span count, and each edge shorter than the
other two together. Knot values must then match too.

### 2.2 Smooth space

Consider a *row*: the line of DOFs crossing an interface, at fixed index j along it. For C^(p-1),
the 2p-1 clamped DOFs nearest the cut depend on p smooth DOFs:

    d = E dhat,     E is (2p-1) x p

E comes from inserting the cut knot from multiplicity 1 up to p (Boehm). It depends only on the p
knots on either side of the cut. For general C^k it is (2k+1) x (k+1), starting from multiplicity
p-k (not yet tested for k < p-1).

Rows j < m are smooth. Rows j >= m, next to the centre, stay C0. Rows of different spokes do not
overlap, so P is assembled row by row, with no global solve.

### 2.3 The cap at the centre

C1 across all three spokes would force every first derivative at the centre to zero, making the
map singular. Hence the C0 cap.

- Coarse mesh: `m = v`, the number of spans along the spoke.
- Cap boundary: `t_c = knot[m]` in the spoke's knot vector, measured from the edge to the centre.
- Inserting a knot xi: `m += 1` if `xi < t_c`, otherwise m is unchanged.

So the cap keeps its parametric size and the spaces are nested. If the cap shrinks with the mesh
they are not nested, and refinement changes the geometry.

Verified for p = 1..4, non-uniform knots, four sets of halves (down to one span each), refinement
factors 1, 2 and 3:

| Property | Result |
|---|---|
| P has full column rank, entries >= 0, rows sum to 1 | all 48 cases |
| C1 across the cut below the cap | jump <= 4e-15 |
| Coarse space contained in refined space | error <= 3e-15 |
| Same, with a shrinking cap (p >= 2) | fails, error 2e-2 to 1e-1 |
| Trace on the outer edge = full smooth spline space | all 48 cases |

L2 projection converges at 3.0 (p = 2) and 4.2 (p = 3) on one triangle with equal halves.

### 2.4 Rational patches

The constraint holds in homogeneous coordinates. With clamped weights w and smooth weights what:

    w = P what,     w*x = P (what*xhat),     Prat = diag(w)^-1 P diag(what)

`Prat` acts on MFEM's rational basis; its rows also sum to 1. If w = 1 then Prat = P. This follows
algebraically from the definitions but has not been run.

### 2.5 The geometry must be in the smooth space

The control points must satisfy the constraint. A bilinear three-quad split does not: convergence
drops to about 1.7. The generator must therefore produce conforming control points, and the reader
must check them.

### 2.6 Other cells: one half knot vector per facet

Split a cell into one block per corner. This gives quads or hexes if every corner has exactly d
edges in d dimensions (a *simple* cell). All parallel block edges then share one half knot vector,
and there is **one independent half X_F per facet F**. An edge e with ends v and w has

    e = X_F(v) | rev(X_F(w)),    F(v) = the facet at v that does not contain e

| Cell | Blocks | Halves | Edge rule | Status |
|---|---|---|---|---|
| Triangle | 3 | 3 | section 2.1 | verified |
| n-gon | n | n | n_i = s_(i-1) + s_(i+1) | verified, n = 3, 5, 6, 7, 8 |
| Tetrahedron | 4 | 4 | n_ab = x_a + x_b (as defined below) | verified |
| Prism, extruded | 3 | 3 + 1 full | triangle x interval | follows from the triangle |
| Extruded n-gon | n | n + 1 full | n-gon x interval | follows from the n-gon |
| Other simple polyhedra | one per corner | one per face | as above | expected, not tested |
| Pyramid | - | - | apex has 4 edges: not simple | see below |

Tetrahedron: x_a is the half for the face opposite corner a. Edge ab is `X_b | rev(X_a)`, and the
hex at corner a is the product of the other three halves. Six edges share four unknowns, so

    n_ab + n_cd = n_ac + n_bd = n_ad + n_bc

Equal counts on all edges (even) always work. The smooth trace on each face is exactly the triangle
space of 2.2 (verified), so two tets, or a tet and a prism, match across a shared triangle if the
edge knots and the caps agree.

In 3D a row is indexed by two numbers (j1, j2) and is smooth if j1 < m1 and j2 < m2. The C0 cap
becomes a tube around each line from the cell centre to a non-quadrilateral face centre. E is
unchanged.

`verify_cells.py` checks rank, non-negativity, partition of unity and nesting for p = 2, 3: ten
n-gon and five tet cases. It does not cover 3D geometry maps, Jacobians, convergence or PDEs.

**Pyramid.** The four base corners give ordinary hexes; the apex does not. The remaining piece is a
tetragonal trapezohedron, for which 40 hexes is the smallest mesh reported by Verhetsel et al.
(44 for the whole pyramid); Xiang and Liu give 36 for the whole pyramid. Options:

1. Avoid pyramids: connect tets to hexes through prisms where the mesh allows it.
2. Collapsed hexes at the apex: few elements, but a singular map and a non-standard basis there.
3. A known 36- or 44-hex template: valid topology, but many patches and little smoothness left.

Recommendation: option 1 now; study option 2 separately if pyramids turn out to be needed.

## 3. Data model

```cpp
/// Patch-topology edge across which the space is C^k instead of C^0.
struct NURBSSmoothInterface
{
   int edge;          // patchTopo edge, shared by exactly two patches
   int continuity;    // k, default p-1
   int cap_vertex;    // patchTopo vertex at the n-gon centre, or -1 for no cap
                      // (3D: a patchTopo face, with cap, m and t_c per running direction)
   int m;             // number of smooth rows, counted from the end opposite cap_vertex
   real_t t_c;        // knot value where the cap starts
};
```

After any knot change m is recomputed from t_c instead of being updated by every refinement
routine:

- `t_c` at the boundary end of the spoke: m is unchanged.
- otherwise: m is the first index, counted from the boundary end, whose knot equals `t_c`.
- no cap: every row is smooth.

This is the "cut as a data member" idea: the cut is a patch-topology vertex, and the patch-local
data that remains is the cap.

### File format

Add a section after `knotvectors`:

```
smooth_interfaces
3
# edge continuity cap_vertex m t_c
```

This needs a **new format version**. In the current reader, an unknown keyword where `weights` is
expected is treated as "unit weights", so an old MFEM or GLVis could misread the file silently.
Solution files stay in ordinary clamped DOFs and are unaffected.

## 4. Neighbouring patches

If a triangle cuts edge AB, the patch on the other side sees two topological edges. Options:

| Option | Assessment |
|---|---|
| Split the neighbour at the cut, add a smooth interface without cap | **Chosen.** Conforming topology, no new concepts |
| Relate knot vectors by concatenation (my earlier suggestion) | Changes `edge_to_ukv`, refinement and I/O throughout |
| MFEM's NC-patch meshes | Might limit propagation; interaction with P not studied |

Consequences of splitting:

- Cuts propagate through quads to the opposite edge, possibly into another n-gon. This always
  terminates, because cuts can only lie on existing knots.
- Interfaces meeting end to end at a cut vertex share row 0. Both give the same relation, so P must
  contain it once.
- Where two smooth interfaces *cross*, the vertex block is the tensor product `E1 x E2`, with
  (2p-1)^2 DOFs mapping to p^2. Rows can then no longer be treated independently. This is step 1c;
  before that, crossings are rejected with an error.

## 5. Changes in MFEM

### What the current code does

| Code | Behaviour | Consequence |
|---|---|---|
| `FiniteElementSpace::Conforming()`, fespace.hpp:643 | true whenever `NURBSext != NULL` | `GetConformingProlongation()` returns NULL, so `SetProlongation()` is **silently ignored** for NURBS |
| `UpdateNURBS()`, fespace.cpp:2725 | does not reset cP or cR | they would be stale after refinement |
| `NURBSExtension::SetKnotsFromPatches()`, nurbs.cpp:5052 | runs after every refinement | the place to recompute m |
| `NURBSExtension(parent, newOrder)` | copies topology, sets weights to 1 | interfaces must be copied too |
| `GetEssentialTrueDofs()`, fespace.cpp:624 | debug check: R and P^T must mark the same DOFs | restricts the choice of R, see below |

### New and changed code

1. `KnotVector::GetSmoothingMatrix(left, right, k, E)`: Boehm insertion for one row.
2. `NURBSExtension`
   - `Array<NURBSSmoothInterface> smooth`, with copy, `Load` and `Print`
   - `BuildSmoothProlongation(SparseMatrix &P, SparseMatrix &R)`
   - `CheckSmoothGeometry(const GridFunction &nodes, real_t tol)`
3. `FiniteElementSpace`
   - `Conforming()`: for NURBS, return `cP == NULL`. All callers need an audit.
   - `UpdateNURBS()`: rebuild cP and cR, using the existing `MakeVDimMatrix` for vdim > 1.
4. Mesh generator: `MakeNGonPatch(edge curves)`, returning quads, interfaces and control points.

**Restriction R.** It must satisfy `R P = I`. Selecting DOFs cannot do that for p >= 2, so use
`(E^T E)^-1 E^T` per row and the identity elsewhere. With rational weights:
`Rrat = diag(what)^-1 R diag(w)`.

**Essential boundary conditions.** Row 0 lies on the outer edge, and P^T marks the full row. The
two halves of a cut edge must therefore have the same boundary attribute; otherwise a condition on
one half would constrain DOFs on the other. The reader should check this.

**Nodes.** The mesh keeps its geometry in clamped DOFs. Refinement stays exact patch by patch, and
nesting (2.3) keeps the control points conforming.

## 6. Steps

Recommended order: 2D n-gons directly after the triangle, because they need almost no new code.

| Step | Cells | New work | Risk |
|---|---|---|---|
| 1 | Triangle | everything in section 5 | low |
| 2 | 2D n-gon | generator only | low |
| 3a | Prism, extruded n-gon | 3D rows, file format, neighbour splitting in 3D | low to medium |
| 3b | Tetrahedron | generator, interior control points, mesh-wide knot matching | medium |
| 4 | Other simple polyhedra | general generator (one half per face) | medium to high |
| - | Pyramid and other non-simple cells | research, see 2.6 | high |

### Step 1a: triangle miniapp, no library changes

One triangle, Poisson, unit weights. P is applied by hand because of `Conforming()`:

```cpp
// Sketch, not compiled. dofsA/dofsB: fes.GetPatchDofs(patch, dofs), ordered i + nx*j.
SparseMatrix P(fes.GetVSize(), nsmooth);
for (const auto &s : interfaces)
{
   DenseMatrix E;                          // (2p-1) x p, same for every row
   SmoothingMatrix(kvLeft, kvRight, E);
   for (int j = 0; j < s.m; j++)
   {
      Array<int> row;                      // 2p-1 dofs: p from the left patch incl. the cut,
      GetCrossingRow(s, j, row);           // then p-1 from the right patch
      for (int i = 0; i < row.Size(); i++)
         for (int q = 0; q < p; q++) { P.Set(row[i], col + q, E(i, q)); }
      col += p;
   }
}
// remaining dofs: identity columns
P.Finalize();
std::unique_ptr<SparseMatrix> A(RAP(P, a.SpMat(), P));   // a assembled without BCs
```

Done when:
- P agrees with `verify_design.py` to 1e-12 (up to numbering)
- Poisson converges at order p in H1 and p+1 in L2 for p = 2, 3, 4
- the geometry is unchanged under refinement to 1e-12

### Step 1b: library integration

Data model, file format, `Conforming()`, `UpdateNURBS()`, R, rational weights, neighbour splitting
without crossings.

Done when: the step 1a problem runs through `FormLinearSystem` as in ex1; save and load round-trips;
a quad-triangle mesh passes a patch test; a circular sector is exact; existing NURBS unit tests pass.

### Step 1c: general 2D meshes

Crossing interfaces, automatic cut propagation, order elevation.

### Step 2: 2D n-gons

Generator that solves for the halves and builds the control points. P is unchanged.

Done when: a pentagon and a hexagon patch in a quad mesh pass a patch test and converge optimally.

### Step 3: 3D

- 3a: extruded triangles and n-gons. P is the 2D matrix times the identity.
- 3b: tetrahedra. First test on one tet in Python: fit a geometry map, check the Jacobian and measure
  L2 convergence. Only then write C++.

Done when: a single cell converges optimally, and a tet-prism-hex mesh passes a patch test.

### Step 4: general polyhedra

Only cells where three edges meet at every corner. Decide after step 3b whether there is a real use.

### Later

- Parallel: `ParFiniteElementSpace::ConstructTrueNURBSDofs` assumes shared DOFs are identical, so P
  must be combined with the parallel true-DOF map.
- H(div) and H(curl) spaces.
- Smooth cap (D-patch or almost-C1) for fourth-order problems. It can replace the C0 cap inside P
  without changing the rest.

## 7. Open questions

1. **Interior control points.** The prototype uses a least-squares fit to the bilinear split with a
   boundary penalty. What to use for curved or rational edges, and how to guarantee a positive
   Jacobian?
2. **Order elevation.** MFEM keeps the old continuity at interior knots, so k should stay fixed as p
   grows. The cap rule for that case is untested.
3. **Repeated interior knots** near the cut or cap are untested.
4. **Callers of `Conforming()`.** How many rely on it being true for NURBS?
5. **Conditioning** of `P^T A P` near the centre has not been measured.
6. **Tet meshes.** The edge rule couples knot counts through the whole mesh. How much local freedom
   is left beyond equal counts everywhere?
