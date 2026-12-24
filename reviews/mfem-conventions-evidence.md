# MFEM conventions — evidence (counts and examples)

Companion to [`mfem-conventions.md`](mfem-conventions.md). All numbers are from
`master` at commit `b4e31481f` (2026-12-24 snapshot of the user's fork).

## How the numbers were made

- **Library set ("lib")**: `git ls-files general linalg mesh fem` restricted to
  `*.hpp *.cpp *.h`, minus third-party `picojson`, `tinyxml2`
  → 589 files (295 `.hpp`, 290 `.cpp`, 4 `.h`), 425 595 lines.
- **Examples set**: `examples/ex*.cpp` (79 files). **Apps set**: all
  `examples/**/*.cpp` + `miniapps/**/*.cpp`.
- **Tests set**: `tests/unit/**/*.cpp` minus Catch2 and the `*_main.cpp`
  drivers (162 files).
- Counts come from `grep`/`awk` regexes on source text, not a C++ parser.
  Expect ±5–10 % error: multi-line declarations are missed, comments and
  strings are sometimes matched. I quote counts as rough proportions, not
  exact facts. Where a regex could be fooled, I say so.
- "Recent" = lines added on `master` since 2024-06-01 in non-merge commits to
  the library dirs (`git log --since=2024-06-01 --no-merges -p`), 200 556
  added lines. Used only to see a trend.

---

## 1. Written sources (what IS written down)

| Source | What it fixes |
|---|---|
| `CONTRIBUTING.md:337-385` "Developer Guidelines" | lean/simple code; basic C++, C++17 "judiciously"; `#ifdef` external deps; Doxygen for *all* new classes/methods/members/functions; LaTeX math `$..$`/`$$..$$`; document limitations and **ownership and lifetime**; `make style` (astyle 3.1); `mfem::out`/`mfem::err` in library; CHANGELOG; `real_t` not `float`/`double` |
| `CONTRIBUTING.md:527-592` PR checklist | builds, `make style`, CHANGELOG, INSTALL, `.gitignore`, makefile+CMake wiring of new examples/miniapps, `doc/CodeDocumentation.dox`; "**Pointer arguments and return values must specify whether ownership is being transferred or lent**"; document tparams, return values, prerequisites, "internal use only" vs user-facing |
| `config/mfem.astylerc` (19 lines) | Allman braces, 3-space indent, 80 col soft limit, `--add-brackets`, `--pad-header`, `--indent-switches`, tabs→spaces, LF |
| `makefile:842-880` `make style` | runs astyle; greps library dirs for `cout`/`cerr` (excludes `general/error.cpp`, `general/globals.?pp`) |
| `config/githooks/pre-push` + `.github/workflows/repo-check.yml` | copyright line `Copyright (c) 2010-<year>, Lawrence Livermore…`; no LGPL text; no old release number; **no Doxygen `\f$` math** (must be `$..$`); branch-history (no large files) |
| `tests/scripts/documentation` | Doxygen build must be warning-free ("correct syntax … `@a`, `@brief`") |
| `tests/unit/README.md:108-125` | test names concise/descriptive; tag tests, class names as tags; special tags `[Parallel]`, `[GPU]`, `[MFEMData]`; no `std::cout` in tests, use `INFO`/`CAPTURE`; `GENERATE` instead of nested loops |
| `.github/copilot-instructions.md` | reviewer checklist: `real_t`, `mfem::out`, ownership/lifetime, serial/parallel parity, backend portability, makefile+CMake wiring, CHANGELOG |

Nothing written covers naming, argument order, error-macro choice, member
naming, file naming, or `Par` naming. Those are below.

---

## 2. Formatting (tool-enforced, for reference)

| Check | Count |
|---|---|
| tabs in lib | 2 lines |
| trailing whitespace in lib | 0 |
| lines > 80 chars | 4 688 / 425 595 (1.1 %; astyle's limit is soft) |
| `if/for/while (` with space vs without | 27 530 vs 13 |
| `{` on own line after `if/for/while` header | all (K&R form: 0) |
| unbraced one-line `if` | 0 (astyle `--add-brackets`) |
| class/struct `{` on own line | 1 174 vs 1 on same line |
| `public:/protected:/private:` at column 0 | 2 137 vs 61 indented |
| copyright header on line 1 | 586 / 589 (missing: `general/zstr.hpp`, `linalg/ordering.?pp` – third-party origin) |

**Not enforced by astyle, but convention**: pointer/reference binds to the name.

| | `T *p` / `T &r` | `T* p` / `T& r` |
|---|---|---|
| pointers | 3 795 | 391 |
| references | 12 300 | 977 |

(≈ 91–93 % name-bound.)

---

## 3. Naming

### 3.1 Files

- 589/589 lib file names are all lower-case. Words joined directly
  (`bilinearform.hpp`, `gridfunc.hpp`, `fespace.hpp`) or with `_` in newer
  files (`fe_coll.hpp`, `face_map_utils.hpp`, `bilininteg_diffusion_pa.cpp`).
- Parallel twin files: `p` + serial name. 13 pairs:
  `pbilinearform pderefmat_op pfespace pgridfunc plinearform pmesh
  pmortarassembler pncmesh pncsubmesh pnonlinearform prestriction psubmesh
  ptransfermap`. Counterexamples (parallel without `p` file):
  `linalg/hypre.?pp`, `general/communication.?pp`, and
  `fem/complex_fem.?pp` which holds both serial and `ParComplex*` classes.
- Suffix families (distinct base names):

| suffix | n | meaning | example |
|---|---|---|---|
| `_ext` | 4 | device "extension" (assembly-level back-end) of a form | `fem/bilinearform_ext.hpp`, `linearform_ext`, `nonlinearform_ext`, `hybridization_ext` |
| `_kernels` | 14 | device kernels (`.hpp` with templates, sometimes `.cpp`) | `fem/integ/bilininteg_mass_kernels.hpp`, `fem/fes_kernels.hpp`, `linalg/kernels.hpp` |
| `_pa` / `_ea` / `_mf` / `_fa` | 25 / 8 / 6 / 1 | per-assembly-level integrator code | `fem/integ/bilininteg_diffusion_pa.cpp`, `…_ea.cpp`, `…_mf.cpp` |
| `_impl` | 4 | template implementation headers | `fem/lor/lor_h1_impl.hpp` |

- Test files: `test_<topic>.cpp` 159/162 (exceptions are helpers:
  `make_permuted_mesh.cpp`, `mesh_test_utils.cpp`, `enzyme/compatibility.cpp`).
- Examples: `exN.cpp` serial, `exNp.cpp` parallel (79 files, 36 serial+parallel
  pairs; `ex11p, ex12p, ex13p, ex32p, ex35p` parallel only;
  `ex23, ex38` serial only).

### 3.2 Classes and structs

Heuristic: `class|struct Name` in lib headers, 1 269 distinct names.

| | count |
|---|---|
| `class`, pure UpperCamelCase | 888 / 1 087 |
| `class`, UpperCamel with a `Family_` prefix/suffix (`H1_`, `L2_`, `ND_`, `RT_`, `TMOP_`, `NURBS_`, `BatchedLOR_`, `…_base`) | ≈ 160 |
| `class`, lower/snake | ≈ 25 — all std-library look-alikes: `socketstream`, `ifgzstream`, `iterator`, `const_iterator`, `ostreambuf`, … |
| `struct`, UpperCamel | 125 / 182; rest are traits/metaprogramming (`is_tuple`, `tuple_size`, `dual`, `tensor` in `fem/dfem`, `linalg/tensor.hpp`) and C wrappers (`_p_Mat`, `gslib` types) |

Family-prefix examples: `H1_HexahedronElement`, `ND_TetrahedronElement`,
`RT_FECollection`, `L2Pos_SegmentElement`, `TMOP_Metric_002`,
`NURBS_HDivFECollection`.

### 3.3 Methods

Heuristic: names of declarations at class indent in lib headers (excl.
`fem/dfem`, tensor headers), 3 710 distinct names.

| form | count | notes |
|---|---|---|
| UpperCamelCase | 3 250 (88 %) | `GetElementDofs`, `AssembleElementMatrix`, `Mult` |
| UpperCamel with `_` part | 167 (4.5 %) | dimension/variant suffixes: `AddMultPA_2D`, `AssembleDiagonalPA_C0_3D`, `AssemblePatchMatrix_fullQuadrature`, `Assemble_ddI1` |
| lowerCamel | 24 | `calcBasis`, `findGlobalRow`, `createDummyVectors` |
| lower / snake | 252 (7 %) | STL-compatible API (`begin end size append clear find`), socket/stream wrappers (`accept attach close open`), TMOP invariant helpers (`ddi1 di2b`), hiop callbacks (`eval_f eval_grad_f`) |
| trailing `_` | 31 | internal helpers next to a public twin: `BuildDofToArrays_`, `MakeRefined_`, `AssembleEA_`, `CopyToHost_`, `ProjectCoefficientElementL2_` |

### 3.4 Free functions

Namespace-level declarations in lib headers, 647 distinct names: UpperCamel 549
(85 %), Upper\_ 32, lower 66. Lower-case ones: `forall`, `forall_2D`,
`forall_3D` (device loops), `mfem_error`, `mfem_warning`, `mfem_backtrace`,
`hypre_ParCSRMatrix*` (extensions named like hypre's), `to_string`-like
utilities (`to_int`, `to_padded_string`, `rand_real`, `ipow`).
UpperCamel examples: `Mult(A,B)`, `Add`, `Transpose`, `RAP`, `ParMult`,
`CalcInverse`, `MultABt`.

### 3.5 Data members

Heuristic: declarations at exactly 3-space indent in lib headers ending in `;`
without `(`, 2 430 distinct names (4 716 declarations).

| form | distinct names | % |
|---|---|---|
| snake_case (`elem_geoms`, `ess_tdof_list`, `own_nodes`) | 1 033 | 43 |
| all lower, one word (`fes`, `mesh`, `height`, `nodes`) | 623 | 26 |
| starts upper — mostly maths symbols and legacy CamelCase (`A`, `B`, `Minv`, `Dim`, `NumOfElements`, `Nodes`, `BCoef`) | 423 | 17 |
| lowerCamel (`fesPrev`, `globalSize`, `isParallel`) | 185 | 8 |
| mixed snake + caps (`int_face_dYdn`, `e_meshOffsets`) | 91 | 4 |
| trailing `_` | 93 | 4 |
| `m_` prefix | 10 | 0.4 |

There is **no** member prefix/suffix rule. `Mesh` itself mixes styles:
`NumOfElements`, `Dim`, `spaceDim`, `elements`, `bdr_attributes`
(`mesh/mesh.hpp`).

### 3.6 Template parameters

- `template <` (space) 1 731 vs `template<` 358.
- `typename` 1 496 vs `class` 270.
- Integer/bool parameters: `T_ALLCAPS` 426 (`T_D1D`, `T_Q1D`), ALL\_CAPS 735
  (`DIM`, `VDIM`, `MD1`, `MQ1`, `NBZ`), lower 231.
- Type parameters: single capital 667 (`T`, `S`, `U`), CamelCase 148,
  lower 456 (mostly `fem/dfem`, `value_type`, `scalar_t`).
- Top names: `T` 519, `T_D1D` 179, `T_Q1D` 174, `MQ1` 112, `DIM` 76, `MD1` 71.

### 3.7 Macros

490 distinct `#define`s in lib; 363 start with `MFEM_` (or `_MFEM_`).
Remaining ones are header guards of contributed code, wrappers for external
libraries (`PCHKERRQ`, `MUMPS_ICNTL`, `GECKO_*`, `CeedHackRealloc`), and
platform shims (`NOMINMAX`, `closesocket`). Every macro of MFEM's own API is
`MFEM_*` (`MFEM_VERIFY`, `MFEM_FORALL`, `MFEM_HOST_DEVICE`, `MFEM_USE_MPI`,
`MFEM_DEPRECATED`, `MFEM_REGISTER_KERNELS`).

### 3.8 Enums

125 enum bodies in lib headers. Two styles:

1. **Classic** — a class/struct acts as namespace, nested unscoped
   `enum Type`: `Geometry::Type` (`fem/geom.hpp:39`), `Ordering::Type`
   (`linalg/ordering.hpp:16`), `BasisType`, `Element::Type`,
   `Operator::Type`, `FaceElementTransformations` masks. 10 enums are literally
   named `Type`, 5 `Mode`.
2. **Scoped** — `enum class`, 36 uses: `AssemblyLevel` (`LEGACY, FULL,
   ELEMENT, PARTIAL, NONE`, `fem/bilinearform.hpp:31`), `ElementDofOrdering`,
   `QVectorLayout`, `FaceType : bool {Interior, Boundary}`
   (`mesh/mesh.hpp:49`), `L2FaceValues : bool {SingleValued, DoubleValued}`.

Values: ALL\_CAPS 235 / 348 (68 %), CamelCase 67 (`Interior`, `Boundary`,
`GaussLegendre`, `Newton`), lower 22.

### 3.9 Common abbreviations (word counts, lib / apps)

| name | lib | apps | meaning |
|---|---|---|---|
| `fes` | 2 505 | 489 | `FiniteElementSpace *`/`&` (lib favourite) |
| `fespace` | 421 | 1 088 | same, favourite in examples |
| `pfes` / `pfespace` | 544 / 37 | 109 / 57 | `ParFiniteElementSpace` |
| `fec` | 469 | 592 | `FiniteElementCollection` |
| `mesh` / `pmesh` | 3 918 / 446 | 8 935 / 1 470 | `Mesh` / `ParMesh` |
| `gf` | 328 | 170 | `GridFunction` |
| `ir` | 2 654 | 316 | `IntegrationRule` |
| `ip` | 3 667 | 393 | `IntegrationPoint` |
| `Trans` / `Tr` / `T` | 1 755 / 748 / (4 019, ambiguous) | | `ElementTransformation` |
| `el`, `fe` | 1 913, 1 192 | | `FiniteElement` |
| `elmat`, `elvect`, `elfun` | 702, 277, 195 | | element matrix / vector / input dof values |
| `dofs`, `vdofs` | 2 034, 659 | | scalar dofs; vector dofs (with `vdim`) |
| `ess_tdof_list` / `ess_bdr` | 271 / 31 | 551 / 575 | list of essential true dofs / boundary-attribute marker |
| `vdim`, `sdim`, `dim` | 1 622, 360, 3 753 | | vector dim, space dim, reference dim |
| `NE`/`ne`, `NQ`/`nq`, `ND`/`nd` | 1 656/1 282, 179/264, 139/588 | | #elements, #quad points, #dofs (kernels use caps) |
| `D1D`, `Q1D` | 4 003, 4 395 | | 1D dofs / 1D quad points in tensor kernels |
| `ldof` `tdof` `vdof` `edof` `ltdof` | 1 154, 2 876, 2 248, 1 380, 278 | | local / true / vector / element / local-true dof |
| `nbr`, `face_nbr` | 1 233, 467 | | face-neighbour (ghost) data in parallel |
| `*_marker` / `*_list` | 1 054 / 817 | | 0/1 array indexed by attribute−1 / array of indices |

### 3.10 Method-name prefixes

Prefix of distinct method names (3 710):

| prefix | n | prefix | n |
|---|---|---|---|
| `Get` | 715 | `Assemble` | 81 |
| `Set` | 377 | `Compute` | 72 |
| `Add` | 129 | `Calc` | 54 |
| `Is` | 46 | `Eval` | 41 |
| `Has` | 11 | `Make` | 41 |
| `Use` | 13 | `Build` | 41 |
| `Owns` | 2 | `Update` | 38 |
| `Enable`/`Disable` | 13 / 4 | `Print` / `Save` / `Load` | 47 / 20 / 21 |
| `Num…` (no Get) | 14 | `Eliminate` | 26 |

- `Use*`: switches a mode on (`UseDevice`, `UseExternalData`,
  `UseFastAssembly`, `UseSparsity`, `UseSundialsLinearSolver`).
- `Has*` / `Owns*` / `Uses*`: queries (`HasBoundaryElements`, `OwnsData`,
  `UsesRaggedTensorBasis`).
- Counts: older short `GetN<X>` (30 names: `GetNE`, `GetNV`, `GetNBE`,
  `GetNDofs`, `GetNEdges`, `GetNFaces`) next to newer `GetNum<X>` (18 names:
  `GetNumElements`, `GetNumIterations`, `GetNumFaces`) and bare `Num<X>`
  (`NumRows`, `NumCols`, `NumFields`). Both `GetNFaces` and `GetNumFaces`
  exist on `Mesh`.
- `Bdr` vs `Boundary` in method names: 72 vs 21 (`AddBdrFaceIntegrator`
  but `AddBoundaryIntegrator`, `GetBdrElementDofs` but
  `GetBoundaryTrueDofs`).
- `Get…Dofs` family (≈ 60 names):
  `Get{Element|BdrElement|Face|Edge|Vertex|Entity|Patch}{Interior}?{V}?Dofs`,
  `Get{Essential|Boundary|Exterior}{True|V}Dofs`. `V` = vector dofs (includes
  vdim components), `True`/`T` = true (conforming, owned) dofs, `L` = local.
- Assembly-level suffixes in integrator API (`fem/bilininteg.hpp`):
  `AssemblePA` 73, `AddMultPA` 38, `AddMultTransposePA` 26, `AssembleMF` 11,
  `AddMultMF` 10, `AssembleDiagonalPA` 11, `AssembleEA` 10, plus
  `…Boundary`, `…InteriorFaces`, `…BoundaryFaces`, `NURBSPA`.

### 3.11 `Par` names

- Classes: 25 `Par<X>` with a serial `<X>`: `ParMesh`, `ParFiniteElementSpace`,
  `ParGridFunction`, `ParBilinearForm`, `ParMixedBilinearForm`,
  `ParLinearForm`, `ParNonlinearForm`, `ParNCMesh`, `ParSubMesh`,
  `ParTransferMap`, `ParNURBSExtension`, … Only 2 without twin
  (`ParAdvectorCGOper`, `ParNCH1FaceRestriction`).
- Hypre-backed parallel linear algebra is `Hypre<X>` (20 classes:
  `HypreParMatrix`, `HypreParVector`, `HyprePCG`, `HypreBoomerAMG`).
- Methods: `Parallel<Verb>` on parallel objects (`ParallelAssemble`,
  `ParallelProject`, `ParallelAverage`, `ParallelEliminateTDofs`) and
  `Par<Verb>` free functions (`ParMult`, `ParAdd`, `ParInnerProduct`,
  `ParNormlp`); accessors `GetParMesh`, `ParFESpace()`.

---

## 4. API shape

### 4.1 Operator interface

- `linalg/operator.hpp:91`: `virtual void Mult(const Vector &x, Vector &y) const = 0;`
- Lib headers, `void Mult(const Vector &x, Vector &y)` single-line form:
  130 declarations, 130 `const`. `MultTranspose` same form: 59/59 `const`.
  `AbsMult` 12/12 `const`.
- `AddMult(const Vector &x, Vector &y, const real_t a = 1.0) const`
  (`linalg/operator.hpp:111`): scale factor last, defaulted.
- Size convention: `y.Size() == Height()`, `x.Size() == Width()`; checked
  with `MFEM_ASSERT(x.Size() == Width(), "")`.
- Solvers: `SetOperator(const Operator &op)` 73 declarations; options by
  setters in `linalg/solvers.hpp:238-319`: `SetRelTol`, `SetAbsTol`,
  `SetMaxIter`, `SetPrintLevel`, `SetPreconditioner(Solver &)`, `SetKDim`.
  `iterative_mode` member selects zero vs given initial guess.

### 4.2 Argument order and outputs

- Element-level integrator API (`fem/bilininteg.hpp:165`):
  `AssembleElementMatrix(const FiniteElement &el, ElementTransformation &Trans, DenseMatrix &elmat)`;
  mixed form: `AssembleElementMatrix2(const FiniteElement &trial_fe, const FiniteElement &test_fe, ElementTransformation &Trans, DenseMatrix &elmat)`
  — inputs, then the (non-const) transformation, output last; trial before test.
- DenseMatrix free functions (`linalg/densemat.hpp:527-612`): output last:
  `Mult(const DenseMatrix &b, const DenseMatrix &c, DenseMatrix &a)`,
  `CalcInverse(const DenseMatrix &a, DenseMatrix &inva)`, `MultABt(A, B, ABt)`.
- Sparse free functions return a new owned pointer
  (`linalg/sparsemat.hpp:756-792`): `SparseMatrix *Transpose(const SparseMatrix &A)`,
  `SparseMatrix *Mult(A, B, …)`, `SparseMatrix *RAP(…)`.
- **Counterexample — output first**: `VectorCoefficient::Eval(Vector &V, ElementTransformation &T, const IntegrationPoint &ip)`
  (`fem/coefficient.hpp:639`), `MatrixCoefficient::Eval(DenseMatrix &K, T, ip)`
  (`:1151`) — 38 `Eval` declarations with output first in that file. Scalar
  `Coefficient::Eval(T, ip)` returns `real_t` (`:93`).
- `Get*` methods (1 475 declarations): `void` + output reference 461,
  return pointer/reference 259, return value 755. `void Get*` with the
  last parameter a non-const reference on the same line: 98 of 250 checkable;
  the rest have the output first then a defaulted option, e.g.
  `GetBoundaryTrueDofs(Array<int> &boundary_dofs, int component = -1)` or
  `GetEssentialTrueDofs(const Array<int> &bdr_attr_is_ess, Array<int> &ess_tdof_list, int component = -1)`
  (`fem/fespace.hpp:1368`). Pattern: *inputs, outputs, defaulted options*.
- Newer `GetElementDofs(int elem, Array<int> &dofs) const` returns
  `DofTransformation *` (`fem/fespace.hpp:941`) — return slot used for an
  extra result while the main output stays a reference.

### 4.3 Const-ness

- `Get*` declarations with a body or `;` on one line: `const` 863,
  non-const 271 (76 % const).
- `Mult`-family on operators: always `const`; `Assemble*` non-const.
- Accessors often come in const/non-const pairs:
  `FiniteElementSpace *FESpace()` / `const FiniteElementSpace *FESpace() const`
  (`fem/gridfunc.hpp:1703-1704`).
- But `FiniteElementSpace::GetMesh() const` returns non-const `Mesh *`
  (`fem/fespace.hpp:637`) — shallow const is common.

### 4.4 Pointer vs reference parameters

Lib headers, parameters of a given type passed by pointer vs reference:

| type | `T *` | `T &` |
|---|---|---|
| `FiniteElement` | 5 | 269 |
| `ElementTransformation` | 2 | 277 |
| `VectorCoefficient` | 27 | 193 |
| `Coefficient` | 53 | 170 |
| `FiniteElementSpace` | 50 | 180 |
| `ParFiniteElementSpace` | 44 | 13 |
| `Mesh` | 54 | 71 |
| `Operator` | 33 | 95 |
| `IntegrationRule` | 33 | 65 |

Pointer parameters mean one of: optional (`const IntegrationRule *ir = NULL`,
28 such defaults; 123 `= NULL` and 134 `= nullptr` pointer defaults overall),
ownership transfer (`AddDomainIntegrator(BilinearFormIntegrator *bfi)`,
"Assumes ownership of @a bfi", `fem/bilinearform.hpp:406`), or historic API
(`BilinearForm(FiniteElementSpace *f)`, `GridFunction(FiniteElementSpace *f)`,
`ParGridFunction(ParFiniteElementSpace *pf)`).

Integrator constructors: `DiffusionIntegrator(Coefficient &q, const IntegrationRule *ir = nullptr)`
(`fem/bilininteg.hpp:2350`): borrowed coefficient by reference, optional rule
by pointer.

### 4.5 Default arguments

≈ 6 200 `name = value` defaults in lib headers (rough). Typical: trailing
`int component = -1`, `real_t a = 1.0`, `bool want_transform = true`,
`const IntegrationRule *ir = NULL`, `int ordering = Ordering::byNODES`.

### 4.6 Update / sequence

- `FiniteElementSpace::Update(bool want_transform = true)` (`fem/fespace.hpp:1537`),
  `GridFunction::Update()` (`fem/gridfunc.hpp:1697`),
  `BilinearForm::Update(FiniteElementSpace *nfes = NULL)` (`fem/bilinearform.hpp:701`),
  `LinearForm::Update()`. After mesh refinement the user calls
  `fes.Update(); x.Update(); a.Update();` (examples ex6, ex15).
- Staleness detection by sequence counters: `GetSequence()` used 73 times
  (`GridFunction::fes_sequence`, `Mesh::sequence`).

---

## 5. Ownership and memory

| pattern | count (lib) |
|---|---|
| `new <Class>` | 1 883 |
| `delete` / `delete[]` | 1 187 |
| `std::unique_ptr` | 248 (226 of the added lines since 2024-06 mention it → mostly recent) |
| `std::shared_ptr` | 116 (linalg 52, fem 63) |
| `OperatorHandle`/`OperatorPtr` | 241 |
| `bool own…` parameters | 129 |
| `own*` identifiers in headers | `own` 113, `own_data` 32, `own_A` 16, `own_mem` 14, `own_qspace` 13, `OwnsData` 12, `own_oper` 12, `ownCoeff` 9, `ownA` 8, `ownReal`/`ownImag` 7, `owns_blocks` 5 … |
| comments "assumes/takes ownership" | 91 |
| comments "not owned / does not own / will not delete" | 255 |
| `unique_ptr` members (3-space indent) | 89 vs ≈ 440 raw pointer members |
| functions returning `std::unique_ptr` | 22 (e.g. `GridFunction::ProlongateToMaxOrder`, `BuildConformingTransferOperator`) |

`bool own…` parameter defaults: `= true` 12, `= false` 10, no default 61.
Examples of `= true`: `OperatorHandle(OpType *A, bool own_A = true)`
(`linalg/handle.hpp:70`), `HypreParMatrix(hypre_ParCSRMatrix *a, bool owner = true)`
(`linalg/hypre.hpp:502`), `VectorArrayCoefficient::Set(int i, Coefficient *c, bool own = true)`
(`fem/coefficient.hpp:855`). No default:
`ProductOperator(const Operator *A, const Operator *B, bool ownA, bool ownB)`
(`linalg/operator.hpp:978`).

`Vector`/`Array` data: `Memory<T>` (`general/mem_manager.hpp`) carries the
ownership flag; API `MakeRef`, `MakeDataOwner`, `SetDataAndSize`,
`StealData`, `LoseData` (379 uses).

### Copy / move policy of big classes (declarations in lib headers)

| class | copy ctor | copy assign | move |
|---|---|---|---|
| `Mesh` | `explicit Mesh(const Mesh &, bool copy_nodes = true)` (`mesh/mesh.hpp:757`) | `= delete` (`:766`) | ctor + assign (`:760,763`) |
| `ParMesh` | `explicit`, deep (`mesh/pmesh.hpp:353`) | `= delete` | yes |
| `FiniteElementSpace` | `(const FiniteElementSpace &orig, Mesh *mesh = NULL, …)` | `= delete` (`fem/fespace.hpp:634`) | no |
| `GridFunction` | shallow fes, copies data (`fem/gridfunc.hpp:112`) | yes | no (Vector's move used) |
| `BilinearForm`, `ParBilinearForm` | private, undefined ("body is undefined", `fem/bilinearform.hpp:158-163`) | private, undefined | no |
| `SparseMatrix` | `(const SparseMatrix &, bool copy_graph = true, …)` | yes | no |
| `Vector`, `Array<T>`, `DenseMatrix`, `Memory<T>`, `HypreParVector` | yes | yes | yes |
| `NURBSExtension` | yes | `= delete` | no |

"Disable copy" idiom: old private-undefined declaration 22, `= delete` on
copy ctor 6 (`FindPointsGSLIB`, `ParticleSet`, `Device`, `MemoryView`,
`FilteredSolver`), `= delete` overall 50.

---

## 6. Errors

| macro / call | lib uses |
|---|---|
| `MFEM_VERIFY` | 2 344 |
| `MFEM_ASSERT` | 1 617 |
| `MFEM_ABORT` | 963 |
| `mfem_error(` | 438 (legacy; 66 in recent added lines vs 1 971 `MFEM_VERIFY`) |
| `MFEM_WARNING` | 72 |
| `MFEM_CONTRACT_VAR` | 127 |
| `MFEM_ASSERT_INDEX_IN_RANGE` | 15 |
| `assert(` | 138 (mostly `fem/moonolith/*`, contributed code) |
| `throw` | 28 (`general/error.cpp` behind `MFEM_USE_EXCEPTIONS`, socket/zstr code) |

Definitions in `general/error.hpp:104-150`: `MFEM_VERIFY(x,msg)` always on;
`MFEM_ASSERT(x,msg)` only with `MFEM_DEBUG`; messages are streamed (`<<`)
into an `ostringstream`; location added automatically.

Message style (3 917 VERIFY/ASSERT calls, joined across lines):

| feature | count |
|---|---|
| empty message `""` | 958 (VERIFY 573/2 324 = 25 %, ASSERT 385/1 593 = 24 %) |
| first character upper-case | 1 908 |
| first character lower-case | 981 |
| uses `<<` streaming | 374 |
| ends with `.` | 651 |
| ends with `!` | 404 |
| starts with `Class::Method` prefix | 94 (legacy style; 230 of the `mfem_error` strings have it) |

`MFEM_ABORT` messages: 929 calls, 712 start upper-case. Frequent texts:
`"Unknown kernel."` 21, `"Unsupported dimension!"` 15,
`"MFEM must be built with MFEM_USE_CEED=YES to use libCEED."` 23,
`"… is not implemented for this class."` 24, `"Not implemented"` 8.

Where used: hot inline accessors use `MFEM_ASSERT` (`general/array.hpp` 17,
`linalg/densemat.hpp` 13, `linalg/vector.hpp` 5); user input and setup use
`MFEM_VERIFY` (e.g. `MFEM_VERIFY(pfes->Conforming(), "not implemented for NC meshes")`);
kernels check sizes with `MFEM_VERIFY(D1D <= DeviceDofQuadLimits::Get().MAX_D1D, "")`.

---

## 7. Documentation

| Doxygen feature | `.hpp` | `.cpp` |
|---|---|---|
| `///` lines | 10 634 | 461 |
| `/**` blocks | 3 973 | 41 |
| `///<` trailing | 559 | 7 |
| `@brief` vs `\brief` | 2 848 vs 36 | 74 vs 0 |
| `@a` vs `\a` | 2 918 vs 8 | |
| `@param` vs `\param` | 2 244 vs 87 | |
| `@return(s)` | 191 | |
| `@note` / `@warning` | 466 / 71 | |
| `@tparam` | 212 | |
| `@name` + `@{ @}` groups | 79 / 87 | |
| inline math `$..$` | 634 | |
| `\f$` | 0 (checked by `repo-check`) | |
| `TODO` / `FIXME|XXX` | 49 / 7 | 157 / 12 |

Doc coverage (method declaration preceded by a comment line, heuristic):

| | documented |
|---|---|
| all method decls (8 535) | 60 % |
| `override` decls (2 409) | 33 % |
| non-override decls (6 126) | 70 % |
| `general/` | 84 % |
| `linalg/` | 70 % |
| `mesh/` | 68 % |
| `fem/` (top + subdirs) | 51 % |
| worst large headers | `fem/kernels.hpp` 0 % (254), `fem/fe/fe_nd.hpp` 1 %, `fem/fe/fe_rt.hpp` 3 %, `fem/bilininteg.hpp` 11 % (417; mostly overrides) |

Deprecation: `MFEM_DEPRECATED` 89 uses, plus `/// (@deprecated) Use …`
or `/// Deprecated. …` comment (`fem/fespace.hpp:1260,1292`).

---

## 8. Layout

### 8.1 Header guards (295 lib headers)

| guard | count |
|---|---|
| `MFEM_<FILENAME>` (`MFEM_BILINEARFORM`) | 143 |
| `MFEM_<FILENAME>_HPP` | 48 |
| other `MFEM_…` (`MFEM_FE_COLLECTION`, `MFEM_LIBCEED_DIFF_HPP`) | 68 |
| `#pragma once` | 25 (`fem/dfem` 10, `fem/integ` 8, `fem/tmop` 4, `linalg` 2, `fem/lor` 1) |
| non-`MFEM_` or none | 10 |

### 8.2 Includes

- Library includes always relative (`"../linalg/linalg.hpp"`): 1 070; never
  `<mfem/…>` or `"mfem/…"`: 0.
- First include in a header: `"../config/config.hpp"` 145 / 295.
- Order inside a header: MFEM headers then system headers 268, system first 8,
  interleaved 19 (`fem/fespace.hpp:15-25`, `mesh/mesh.hpp:15-32`).
- First include in a `.cpp`: own header 110, `../pa.hpp`-style shared
  include 39, `config.hpp` 34, umbrella (`fem.hpp`, `mesh_headers.hpp`) 17+14.
- Umbrella headers list the user-facing headers: `fem/fem.hpp` 46/70 top-level
  `fem` headers; `linalg/linalg.hpp` 38/48; `mesh/mesh_headers.hpp` 18/26.
  Not listed: `_ext`, `_kernels`, `kernels.hpp`, `kernel_dispatch.hpp`, the
  `t*.hpp` template-FE headers, `p*` internals — i.e. internal headers.

### 8.3 Optional features

`#if…MFEM_USE_*` in lib: MPI 647, CUDA 109, HIP 71, CEED 71, LAPACK 56,
OPENMP 40, MEMALLOC 35, SINGLE 25, GSLIB 23, ADIOS2 21, RAJA 19, OCCA 19,
AMGX 19, DOUBLE 18, PETSC 17.

- Parallel headers wrap their whole body in `#ifdef MFEM_USE_MPI`
  (15/18 `p*.hpp`; the 3 others are `point.hpp`, `pyramid.hpp` — not
  parallel — and `submesh/ptransfermap.hpp`, which is only included from
  guarded code).
- `#endif` with comment: 351 / 2 865 in total; 190 of the commented ones name
  the `MFEM_USE_*` macro (`#endif // MFEM_USE_MPI`, `fem/pgridfunc.hpp`).

### 8.4 Namespaces

- `namespace mfem` opened 557 times (+10 `mfem::future`, 2 `mfem::internal`).
- Kernel helpers live in nested `namespace internal` (80), `detail` (19),
  `kernels` (3), `quadrature_interpolator` (13).
- Closing comment `} // namespace mfem`: files ending with a `} // …` comment
  383, plain `}` 206.
- `using namespace std;` in 43 `.cpp` files, never at file scope in a header
  (one inside a function in `general/mem_manager.hpp:582`).
- File-local helpers: `static` free functions in `.cpp` 353; anonymous
  namespaces 14.

### 8.5 Device code

| construct | lib uses |
|---|---|
| `mfem::forall` / `forall_2D` / `forall_3D` | 334 / 144 / 44 |
| legacy `MFEM_FORALL*` macros | 8 |
| `.Read(` / `.Write(` / `.ReadWrite(` | 1 741 / 336 / 366 |
| `HostRead` / `HostWrite` / `HostReadWrite` | 260 / 193 / 175 |
| `Reshape(` | 1 797 |
| `MFEM_HOST_DEVICE` | 1 430 |
| `MFEM_SHARED` / `MFEM_FOREACH_THREAD` / `MFEM_SYNC_THREAD` | 469 / 1 525 / 629 |
| `MFEM_REGISTER_KERNELS` | 62 (macro in `fem/kernel_dispatch.hpp`) |
| `Specialization<` / kernel instance | 540 |
| `T_D1D ? T_D1D : d1d` idiom | 347 (`fem/integ/bilininteg_mass_kernels.hpp:133`) |
| `template <int T_D1D = 0, …>` | 163 |
| `MAX_D1D` checks | 506 |
| `UseDevice(` | 423 |

Names of `Reshape` results: upper-case (`X`, `B`, `QQ`) 935, `d_` prefix 144,
other lower 533. Names of `.Read()` results: `d_` 217, upper 211, other 337 —
mixed.

### 8.6 Language features

| feature | lib | added since 2024-06 |
|---|---|---|
| `real_t` | 13 564 | 10 234 |
| `double` | 1 532 (`fem/gslib*` ≈ 700, hiop 85, sundials 72, simd …; 0 in `fem/bilininteg.cpp`) | 1 540 (mostly gslib port) |
| `float` | 113 | |
| `NULL` | 2 387 | 499 |
| `nullptr` | 901 | 806 |
| `auto` | 4 216 (`fem/integ` 1 372, `fem/dfem` 371) | 5 344 |
| `override` (without `virtual`) | 2 721 lines; with `virtual` 21 | 2 414 |
| `final` | 84 | |
| `constexpr` / `if constexpr` | 1 364 / 222 | – / 438 |
| `std::vector` vs `Array<` | 613 vs 5 364 | 795 vs 4 263 |
| `Array2D<` | 93 | |
| `std::map`/`unordered_map` | 172 | |
| `std::function` | 50 | |
| `std::array` / `std::tuple` | 247 / 33 | |
| lambdas (approx.) | 822 | |
| `static_cast` vs C-style `(int)`… | 390 vs 449 | |
| `enum class` vs `enum` | 36 vs 159 | |
| `int` vs `size_t` params | 5 928 vs 138 | |
| `HYPRE_BigInt`/`long long`/`int64_t` params | 31 | |
| `int Size() const` | 18/18 sizes are `int` | |

---

## 9. Examples and miniapps

- 79 `examples/ex*.cpp`. Header block in all 79: banner `// MFEM Example N`,
  `// Compile with: make exN`, `// Sample runs:`, `// Description:`;
  27 have `// Device sample runs:`. Long runs excluded from CI with `* `
  prefix (written in CONTRIBUTING).
- `OptionsParser` 79/79; `args.Parse(); if (!args.Good()) { args.PrintUsage(…); return 1; } args.PrintOptions(…);` 65/79.
- Numbered step comments `// 1. Parse command-line options.` 77/79.
- `using namespace std; using namespace mfem;` 79/79.
- `Mpi::Init(); Hypre::Init();` in all 41 parallel examples.
- Output via `cout` 486 vs `mfem::out` 106 (allowed by CONTRIBUTING).
- Typical flow: `FormLinearSystem` 42, `RecoverFEMSolution` 41,
  `GetEssentialTrueDofs` 39, `Array<int> ess_bdr(mesh.bdr_attributes.Max())` (273 `attributes.Max()` in apps).
- Miniapps: 111/160 `.cpp` use `OptionsParser`; 92 have `Sample runs:`
  (the rest are helper sources in `miniapps/common`, etc.).

Command-line options across examples + miniapps (785 distinct short/long pairs):

| short | long | uses |
|---|---|---|
| `-vis` / `-no-vis` | `--visualization` / `--no-visualization` | 206 / 206 |
| `-o` | `--order` | 178 |
| `-m` | `--mesh` | 156 |
| `-d` | `--device` | 73 |
| `-p` | `--send-port` (vis port) | 58 |
| `-rs` / `-rp` | `--refine-serial` / `--refine-parallel` | 56 / 40 |
| `-sc` / `-no-sc` | `--static-condensation` | 45 / 44 |
| `-pa` / `-no-pa` | `--partial-assembly` | 43 / 43 |
| `-fa`, `-ea` | `--full-assembly`, `--element-assembly` | 8, 7 |
| `-dt`, `-tf`, `-vs`, `-s` | `--time-step`, `--t-final`, `--visualization-steps`, `--ode-solver` | 38, 30, 28, 24 |
| `-visit`, `-paraview` | `--visit-datafiles`, `--paraview-datafiles` | 18, 6 |

Booleans always as `-x` / `-no-x` pairs. Long options use `--kebab-case`;
3 exceptions with a single dash long form (`-verbose`, `-Ametric`,
`-no-compare-element`). Collisions exist: `-p` means `--send-port` (58) or
`--problem` or `--problem-type` (28; plus `-prob --problem` 9); `-m` means `--mesh` in 156 of 167 uses.

---

## 10. Unit tests

- 162 test sources, 159 named `test_*.cpp`, placed in
  `tests/unit/{general,linalg,mesh,fem,ceed,dfem,enzyme,miniapps}` mirroring the
  library dirs.
- `#include "mfem.hpp"` 160/162; `#include "unit_tests.hpp"` 149;
  `using namespace mfem;` 130/162; 63 files wrap helpers in a namespace
  (`namespace mfem` 17, anonymous 9, topic namespaces like `pa_kernels`).
- `TEST_CASE` 599, 592 with tags. Names: 477 contain spaces
  ("Mass Boundary Diagonal PA", "Simplex integration rules"); 112 one-word
  CamelCase.
- 223 distinct tags; 180 UpperCamel (`[NCMesh]` 40, `[Mesh]` 27,
  `[PartialAssembly]` 22, `[NURBS]` 11, `[LOR]` 11); 43 others are class names
  with `_` (`[H1_HexahedronElement]`) or lower (`[dFEM]`, `[zlib]`).
  Special: `[Parallel]` 83, `[GPU]` 72, `[MFEMData]` 14.
- Parallel tests sit in the same file, under `#ifdef MFEM_USE_MPI` (51/52 files
  that use `[Parallel]`), rather than in separate `test_p*.cpp` files.
- Macros: `SECTION` 1 627, `GENERATE` 447, `REQUIRE` 3 150, `CHECK` 411,
  `INFO`/`CAPTURE` 308; Catch matchers and `TEMPLATE_TEST_CASE` 0;
  `Approx(` 13 — tolerances are usually explicit (`REQUIRE(err < tol)`).
- `launch_all_non_regression_tests` (`--all`) gates 19 slow cases.
