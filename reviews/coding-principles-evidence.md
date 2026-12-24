# Evidence: design principles in MFEM

All line numbers are for `master` at `b4e31481f`. "Library" = `general/`,
`linalg/`, `mesh/`, `fem/` (586 files, 426 760 lines; this includes
contributed code such as `fem/moonolith`, `fem/gslib`). Counts are from regex
scans, not a C++ parser; expect ±5–10 %. The scripts are in
[`coding-principles-scripts/`](coding-principles-scripts/) (run from the repo
root with `python3 -I <script>`).

Conventions already measured on branch `review-mfem-conventions`
(`reviews/mfem-conventions-evidence.md`) are reused and marked **[conv §n]**.

---

## E1. Rule of three / five / zero

Script `ro3.py` finds 1 292 class/struct bodies in library headers and records
which special members each declares.

| class shape | count |
|---|---|
| declares none of dtor / copy / move (rule-of-zero shape) | 910 (70 %) |
| non-trivial destructor (not `= default`, not `{ }`) | 243 |
| … of those, declare copy ctor **and** copy assign (or delete them) | 28 |
| … declare only one of copy ctor / copy assign | 12 |
| … declare **neither** copy ctor nor copy assign | **203** (84 % of 243) |
| … of the 203, have raw-pointer data members | 100 |
| full rule of five (dtor + copy + move, both kinds) | 11 (e.g. `Vector`, `Mesh`, `Array`) |
| classes with `unique_ptr` members and no destructor (true rule of zero for owning classes) | 28 |

A non-trivial destructor with no copy declarations means the compiler still
generates a member-wise copy. If the destructor deletes a pointer, a copy
double-deletes.

**Checked by compiling.** `coding-principles-scripts/copytest.cpp` compiles
with `g++ -std=c++17 -fsyntax-only` against master (serial CMake config). It
copy-constructs:

| class | header | destructor deletes |
|---|---|---|
| `TripleProductOperator` | `linalg/operator.hpp:1047` | `A`,`B`,`C` if owned (`linalg/operator.cpp:518-523`) |
| `ProductOperator` | `linalg/operator.hpp` | `A`,`B` if owned (`linalg/operator.cpp:441-445`) |
| `NonlinearForm` | `fem/nonlinearform.hpp:24` | `Grad`, `cGrad`, all integrators, `ext` (`fem/nonlinearform.cpp:694-706`) |
| `DenseMatrixInverse` | `linalg/densemat.hpp:856` | factor data if `own_data` (`linalg/densemat.cpp:4144`) |
| `H1_FECollection` | `fem/fe_coll.hpp` | element objects and dof tables (`fem/fe_coll.cpp:2153-2163`) |
| `TransposeOperator` | `linalg/operator.hpp` | (non-owning; copy is harmless — control case) |

All compile, i.e. the dangerous copy is available. No test of actual double
free was run (no library build); the destructor code above makes it certain
for owning instances.

Also: `Operator &a = …; a = b;` compiles (slicing assignment through the
polymorphic base, `copytest.cpp` f8). `Operator` (`linalg/operator.hpp:26`)
does not delete or protect its copy operations.

Classes that do it right (examples):
- `Vector` (`linalg/vector.hpp:81`) and `Array<T>` (`general/array.hpp:118`):
  full rule of five, destructor `data.Delete()`.
- `Mesh`: explicit deep copy ctor, copy assign `= delete`, move ctor/assign
  (`mesh/mesh.hpp:757-766`) [conv §5].
- `BilinearForm`: copy ctor/assign private and undefined (old C++98 idiom,
  `fem/bilinearform.hpp:158-163`) [conv §5].
- 22 classes use the private-undefined idiom, 6 use `= delete` on the copy
  ctor [conv §5].

Base classes with the most "rule of three" gaps among the 203: no base 57,
`Solver` 18, `Operator` 14, `TMOP_Combo_QualityMetric` 12,
`FiniteElementCollection` 10, `HypreSolver` 9. Largest by raw-pointer members:
`TMOP_Integrator` (`fem/tmop.hpp:1396`, 20 raw pointers),
`TMOPHRSolver` (`fem/tmop_amr.hpp:194`), `NURBS_HDivFECollection`
(`fem/fe_coll.hpp:807`), `SuperLUSolver` (`linalg/superlu.hpp:161`).

## E2. RAII

| pattern | library count |
|---|---|
| `new X` | 2 218 (fem 1 184, mesh 633, linalg 576, general 120) |
| `delete` | 1 204 |
| `std::unique_ptr<` | 248 [conv §5: mostly added since 2024] |
| `std::make_unique` | 27 |
| `std::shared_ptr<` | 117 |
| `new` on a line with `unique_ptr`/`reset(` | 124 |
| explicit `.Delete()` on `Memory<T>` | 84 |
| the word "RAII" in a comment | 1 (`general/adios2stream.hpp:99`) |

- Resource wrappers do exist and release in destructors: `Vector`, `Array`,
  `HypreParMatrix`, `HypreSolver` and subclasses (`HYPRE_*Destroy` in dtors),
  `Mpi` singleton finalizes MPI in its destructor
  (`general/communication.hpp:111-117`), `OperatorHandle` (241 uses) owns an
  operator by flag.
- `Memory<T>` is **deliberately not RAII**: `~Memory() = default;` with the
  doc "The destructor will NOT delete the current memory"
  (`general/mem_manager.hpp:281-283`). It is a trivially copyable handle so
  that it can be captured by value in device lambdas; `Vector`/`Array` add the
  RAII layer.
- Most owning members are raw pointers + `bool own…` + hand-written `delete`
  in the destructor (≈ 440 raw pointer members vs 89 `unique_ptr` members
  [conv §5]). Such code is not exception-safe: if a constructor fails half way
  (with `MFEM_USE_EXCEPTIONS=YES`), earlier `new`s leak.

## E3. "A library has no policy"

**Process termination.**
- Every failed `MFEM_VERIFY`/`MFEM_ABORT`/`MFEM_ASSERT` calls
  `mfem_error()` (`general/error.hpp:65`, `[[noreturn]]`), which prints, then
  either throws `ErrorException` **only if** built with
  `MFEM_USE_EXCEPTIONS=YES` (default `NO`: `config/defaults.mk:160`,
  `config/defaults.cmake:27`), else calls `MPI_Abort` on the global
  communicator and `std::abort()` (`general/error.cpp:157-185`).
- So the default build kills the whole MPI job on any checked error, about
  4 900 call sites (VERIFY 2 344, ASSERT 1 617, ABORT 963 [conv §6]).
- A switch exists: `set_error_action(MFEM_ERROR_THROW)`
  (`general/error.hpp:36`) — mechanism offered, but only in an opt-in build.
- `std::exit(1)` appears once in the library: `OptionsParser::ParseCheck`
  (`general/optparser.cpp:255-270`) — it also calls `Mpi::Finalize()`. This
  is a helper for drivers, so it is a reasonable place.

**Printing.**
- `std::cout`/`cerr` are banned in the library (enforced by `make style`)
  [conv §0]; output goes to `mfem::out`/`mfem::err`
  (`general/globals.hpp:66,71`), which the user can redirect or `Disable()`.
  This is a real mechanism.
- 379 `out <<` statements in library `.cpp` files; top files
  `linalg/solvers.cpp` 95 (guarded by `print_level`), `fem/fmsconvert.cpp`
  51, `mesh/mesh.cpp` 26, `general/socketstream.cpp` 24.
- Some print unconditionally, e.g. `mesh/mesh.cpp:6387`
  ("Refining NURBS from refinement file"), `mesh/mesh.cpp:1269`.
- `MFEM_WARNING` (71 uses) prints to `mfem::out` and continues
  (`general/error.cpp:188-195`).
- Defaults: MFEM's own `IterativeSolver` defaults to silent
  (`print_level = -1`, `linalg/solvers.hpp:156`). The hypre wrappers default
  to printing: `HypreBoomerAMG::SetDefaultOptions` sets `print_level = 1`
  (setup statistics; `linalg/hypre.cpp:5235-5268`), `HypreAMS` calls
  `HYPRE_AMSSetPrintLevel(ams, 1)` (`linalg/hypre.cpp:5791`) and
  `HypreADS` likewise (`:6163`); `print_level = 1` members at
  `linalg/hypre.hpp:2030,2104`. Examples/miniapps/tests call
  `SetPrintLevel(0)` 131 times to turn this off.

**Global state.**
- Process-wide singletons: `Device` (`general/device.hpp:134,159`, one
  device configuration per process), `MemoryManager mm`
  (`general/mem_manager.hpp:1454`), `Hypre` (`linalg/hypre.hpp:138`),
  `Mpi` (`general/communication.hpp:111`), `Sundials`, `GPUBlas`, `Magma`,
  `BatchedLinAlg`, `KernelReporter`, per-kernel registries
  (`fem/kernel_dispatch.hpp:84`), `mfem_error_action`
  (`general/error.cpp:44-46`).
- `Hypre::Init()` sets hypre global options on the user's behalf
  (`linalg/hypre.cpp:32-47, 85-121`: `HYPRE_SetSpGemmUseCusparse(0)`,
  `HYPRE_SetSpMVUseVendor(0)`, memory location / execution policy from
  `Device`). Documented in comments, overridable afterwards by calling hypre.
- Build options select behaviour at compile time: 50 `MFEM_USE_*` options in
  `config/defaults.mk`.

## E4. Composition vs inheritance

Script `inh.py` (bases from class heads; template arguments make the
"multiple base" count noisy).

| measure | value |
|---|---|
| classes/structs in library headers | 1 235 unique names |
| with at least one base | 890 (72 %) |
| inheritance depth 0/1/2/3/4/5 | 345 / 296 / 308 / 194 / 84 / 8 |
| most-derived-from bases | `NodalFiniteElement` 52, `Operator` 48, `TMOP_QualityMetric` 43, `BilinearFormIntegrator` 37, `Solver` 36, `VectorFiniteElement` 36, `FiniteElementCollection` 34, `Coefficient` 28, `ODESolver` 21 |
| genuine multiple inheritance | ≈ 15 (PETSc, SUNDIALS, Ginkgo wrappers, `strict_fstream`) |

Deepest chains (5): `EliminationCGSolver → EliminationSolver →
ConstrainedSolver → IterativeSolver → Solver → Operator`;
`AlgebraicMultigrid → GeometricMultigrid → Multigrid → MultigridBase →
Solver → Operator`; `VectorIdentityInterpolator → IdentityInterpolator →
DiscreteInterpolator → BilinearFormIntegrator → NonlinearFormIntegrator →
Integrator`.

**Composition used well** (strategy objects plugged into containers):
- forms hold integrators: 88 `Add…Integrator(...)` declarations in
  `fem/*.hpp`;
- integrators hold `Coefficient`s (non-owning pointer [conv §4.4]);
- `IterativeSolver::SetOperator` / `SetPreconditioner(Solver &)`
  (`linalg/solvers.hpp:319`); operator algebra by wrapping
  (`ProductOperator`, `TripleProductOperator`, `RAPOperator`,
  `ConstrainedOperator`).
- `BilinearForm` delegates assembly levels to an extension object `ext`
  (`fem/bilinearform.cpp:1251-1261`), i.e. composition (bridge) instead of a
  subclass per assembly level.

**Implementation inheritance** ("is-a" used to reuse data):
- 14 classes derive from `Vector`: `GridFunction`, `LinearForm`,
  `QuadratureFunction`, `ComplexGridFunction`, `ParComplexGridFunction`,
  `BlockVector`, `HypreParVector`, `PetscParVector`, `SundialsNVector`,
  `CoefficientVector`, … A `GridFunction` inherits `Vector::SetSize`
  (`linalg/vector.hpp:167`), which can make its size disagree with its
  `FiniteElementSpace`.
- `BilinearForm : public Matrix` (`fem/bilinearform.hpp:60`); `Par*` twins
  derive from their serial class (`ParMesh : Mesh`, `ParFiniteElementSpace :
  FiniteElementSpace`, `ParGridFunction : GridFunction`).

## E5. SOLID

### SRP (size of central classes)

| class | header lines of class body | ≈ method declarations | .cpp size |
|---|---|---|---|
| `Mesh` (`mesh/mesh.hpp:66`) | 2 718 | ≈ 430 | `mesh/mesh.cpp` 16 172 lines |
| `GridFunction` (`fem/gridfunc.hpp:52`) | 1 824 | ≈ 165 | 5 944 |
| `FiniteElementSpace` (`fem/fespace.hpp:209`) | 1 428 | ≈ 203 | 4 837 |
| `Vector` (`linalg/vector.hpp:81`) | 510 | ≈ 102 | — |
| `Operator` (`linalg/operator.hpp:26`) | 316 | ≈ 46 | — |
| `Coefficient` (`fem/coefficient.hpp:69`) | 43 | ≈ 11 | — |

`Mesh` reads files in ~15 formats, writes ~6, refines (conforming,
NC, NURBS), reorders, computes geometry and quality, holds topology tables
and curvature nodes. `GridFunction` projects, interpolates, computes 12
`ProjectCoefficient` overloads, error norms and I/O.

### OCP

- Extension by subclassing is the normal path: new `Coefficient`,
  `BilinearFormIntegrator`, `Solver`, `FiniteElement`,
  `FiniteElementCollection`, TMOP metrics — no library edit needed.
- Closed-for-modification is broken in the device path: kernels are
  registered per `(D1D,Q1D)` (`MFEM_REGISTER_KERNELS` in 11 files) and older
  ones switch on `(D1D << 4) | Q1D` (8 files) [conv B12]; adding a new order
  means editing the library. 34 `switch` statements on geometry/basis type.
- `dynamic_cast` 566 times in the library (top: `linalg/petsc.cpp` 28,
  `fem/tmop_tools.cpp` 28, `fem/tmop.cpp` 25, `fem/bilinearform_ext.cpp` 23,
  `fem/transfer.cpp` 20, `fem/restriction.cpp` 20). Example of type tests
  that a new element type must know about: `fem/restriction.cpp:51-54`.

### LSP

- 30 virtual defaults in library headers just abort (pattern
  `virtual … { MFEM_ABORT(…) }`; `Operator`, `DenseMatrix`-family, solvers), e.g. `MultTranspose`,
  `AbsMult`, `AbsMultTranspose` (`linalg/operator.hpp:97-107`). 36 inline
  overrides do nothing but abort (e.g. `linalg/hypre.hpp:1301`,
  `linalg/blockmatrix.hpp:108`, `linalg/operator.hpp:1240`). ≈ 100
  "not implemented" aborts overall.
- Integrator bases: 30 of the 32 `BilinearFormIntegrator::` method
  definitions in `fem/bilininteg.cpp` and 14 of 14
  `NonlinearFormIntegrator::` definitions in `fem/nonlininteg.cpp` do
  nothing but `MFEM_ABORT` (e.g. `AssemblePA`, `fem/bilininteg.cpp:24-28`). A caller holding an
  integrator cannot know which assembly levels work without trying.
- `Solver::SetOperator(const Operator &)` is accepted by direct solvers that
  only work for one concrete type and check at run time:
  `UMFPackSolver`/`KLUSolver` `dynamic_cast` to `SparseMatrix` +
  `MFEM_VERIFY(mat, "not a SparseMatrix")` (`linalg/solvers.cpp:3384-3385,
  3569-3570`).
- `BilinearForm` is-a `Matrix`, but `Elem(i,j)` and `Inverse()` dereference
  `mat` without a check (`fem/bilinearform.cpp:205-218`); with partial
  assembly `mat` is null.
- Name hiding instead of overriding: `ParMesh::GetBoundingBox`
  (`mesh/pmesh.hpp:831`) computes a global box with `MPI_Allreduce`
  (`mesh/pmesh.cpp:6420-6432`), but `Mesh::GetBoundingBox`
  (`mesh/mesh.hpp:1379`) is not virtual, so through a `Mesh &` a `ParMesh`
  returns its local box. Same for `GetCharacteristics`
  (`mesh/mesh.hpp:1381`, `mesh/pmesh.hpp:833`). Script found 8 such names on
  `ParMesh`, 5 on `ParFiniteElementSpace`, 3 on `ParGridFunction`.

### ISP

Virtual functions in central base classes (regex on class body):

| base | virtual functions |
|---|---|
| `Operator` | 24 |
| `NonlinearFormIntegrator` | 16 |
| `BilinearFormIntegrator` | 29 (own) + 16 inherited |
| `FiniteElement` | 27 |
| `GridFunction` | 63 |
| `FiniteElementSpace` | 30 |
| `Mesh` | 34 |
| `Vector` | 9 |
| `Coefficient` | 4 |

`Operator` mixes the action (`Mult`) with linear-system helpers
(`FormLinearSystem`, `RecoverFEMSolution`, `GetGradient`,
`GetProlongation`, …). Integrators carry one method per assembly level ×
operation (`AssemblePA`, `AssembleEA`, `AssembleMF`, `AddMultPA`,
`AssembleDiagonalPA`, …).

### DIP

- Good: solvers depend on `Operator`; forms on `BilinearFormIntegrator`;
  integrators on `Coefficient`; device code on `Device`/`MemoryManager`
  interfaces.
- Concrete dependencies: forms depend on the concrete `FiniteElementSpace`
  class; parallel code depends directly on hypre (`HypreParMatrix`
  everywhere in `p*.cpp`); `dynamic_cast` to concrete types (above).

## E6. DRY, KISS, YAGNI

**Duplication** (script `dup.py`: identical 10-line windows after removing
blank/comment/brace lines):

| dir | lines in a duplicated window | share |
|---|---|---|
| general | 166 / 15 606 | 1.1 % |
| linalg | 1 800 / 46 103 | 3.9 % |
| mesh | 1 650 / 40 054 | 4.1 % |
| fem | 18 424 / 146 063 | 12.6 % |
| **all** | 22 040 / 247 826 | **8.9 %** |

Top pairs: `fem/integ/bilininteg_hcurl_kernels.hpp` ↔
`bilininteg_hcurlhdiv_kernels.hpp` (200 shared windows),
`fem/fe/fe_fixed_order.cpp` with itself (218), `fem/gslib/findptsedge_local_2.cpp`
↔ `_3.cpp` (101), `fem/fe/fe_h1.cpp` ↔ `fe_l2.cpp` (83),
`mesh/submesh/transfermap.cpp` ↔ `ptransfermap.cpp` (48),
`fem/tmop/tools/energy2.hpp` ↔ `energy3.hpp` (58).

- 136 `void` functions in `fem/` exist as both `…2D` and `…3D` variants
  (e.g. `AddMultPA`, `AssembleDiagonalPA`).
- Serial/parallel twins: `mesh/submesh/transfermap.cpp` and
  `ptransfermap.cpp` share 222 of 257 lines (difflib); `examples/ex1.cpp`
  and `ex1p.cpp` share 156 of 302 lines; 41 parallel example twins.

**KISS / YAGNI signals**

- 50 `MFEM_USE_*` build options (`config/defaults.mk`).
- `AssemblyLevel` has 5 values incl. two names for 0 (`LEGACY`, `LEGACYFULL`)
  (`fem/bilinearform.hpp:38-43`).
- `Mesh`: 14 constructors + 10 `static Mesh Make…` factories.
- Two kernel dispatch mechanisms coexist (registry vs hand switch).
- `fem/dfem`: 7 549 lines, 210 `template <` lines, `std::false_type` traits
  (heavy metaprogramming, new).
- 689 `#define` in the library; 89 `MFEM_DEPRECATED` APIs kept for
  compatibility, e.g. `Vector::operator real_t *()`
  (`linalg/vector.hpp:247-250`).

## E7. Extra principles

### Const-correctness

- `Mult(const Vector &, Vector &) const` everywhere (130/130 [conv A8]).
- Getters const in 76 % [conv B18], but const is shallow:
  `Mesh *FiniteElementSpace::GetMesh() const` (`fem/fespace.hpp:637`).
- `mutable` 639 times (fem 458, linalg 143) — mostly work vectors so that
  `Mult` can be `const` (e.g. `linalg/solvers.hpp:350,387,484`).
- `const_cast<` 291 times, e.g. `linalg/solvers.cpp:3384`
  (`const_cast<SparseMatrix *>(dynamic_cast<const SparseMatrix *>(&op))`).

### Zero overhead ("don't pay for what you don't use")

- Optional libraries are compile-time (`MFEM_USE_*`), not runtime.
- `MFEM_ASSERT` compiles away in release [conv §6]; hot accessors use it
  (`general/array.hpp` 17, `linalg/densemat.hpp` 13).
- Legacy assembly calls a virtual `Coefficient::Eval` per quadrature point
  (`fem/bilininteg.cpp:579,673-686`); the PA path evaluates once into a
  `CoefficientVector` (`fem/coefficient.hpp:2629`) and uses templated
  kernels.
- `Vector` has a virtual destructor and 9 virtual functions
  (`linalg/vector.hpp:517-520`): every `Vector` carries a vtable pointer and
  `Read()` is a virtual call.

### Explicit ownership

From [conv §5]: 129 `bool own…` parameters; defaults vary (`= true` 12,
`= false` 10, none 61); 91 "takes ownership" + 255 "not owned" comments;
22 functions return `std::unique_ptr`; free functions like `Transpose`,
`RAP`, `Mult` return owning raw pointers. `CONTRIBUTING.md` requires the
doc to state ownership.

### Fail fast / design by contract

- 2 344 `MFEM_VERIFY` (always on), 1 617 `MFEM_ASSERT` (debug only), 963
  `MFEM_ABORT`; 25 % of VERIFY/ASSERT messages are empty `""` [conv §6].
- `assert(` 138, nearly all in contributed `fem/moonolith`.
- Gaps: unchecked null in `BilinearForm::Elem` (above); `Operator` defaults
  that fail only when called.

### Least astonishment

- `ParMesh::GetBoundingBox` vs `Mesh::GetBoundingBox` (above).
- `Vector &operator=(real_t)` fills all entries (`linalg/vector.hpp:333`);
  `Array<T>` converts implicitly to `T *` (`general/array.hpp:153`).
- hypre preconditioners print by default, MFEM solvers do not (E3).
- Ownership default differs per class (E7 explicit ownership).
- 86 `explicit` constructors in library headers; many single-argument
  constructors are implicit.
