# The coding rules of MFEM (written and unwritten)

Reference for reviewing branches against MFEM style. Based on `master` at
`b4e31481f`. Every rule points to the numbers and examples in
[`mfem-conventions-evidence.md`](mfem-conventions-evidence.md) (§ = section
there).

**How to read the strictness column**

| label | meaning | how to use it in a review |
|---|---|---|
| **Enforced** | a tool or CI check fails otherwise | must fix |
| **Always** | ≥ 95 % of library code follows it; exceptions are third-party or special cases | flag every deviation |
| **Mostly** | ~75–95 % | flag a deviation in new code; fine if the file around it does the same |
| **Mixed** | < 75 %, no clear majority | not a rule — follow the file you are editing |

"Written" = stated in `CONTRIBUTING.md`, `config/mfem.astylerc`, CI scripts,
`tests/unit/README.md` or `.github/copilot-instructions.md`.

Counts are from regex scans, not a parser (±5–10 %). The rule statements are
my reading of those counts. I am confident about Enforced/Always rules; the
Mostly/Mixed boundaries are judgement calls.

---

## 0. What is written down (short)

1. Format with `make style` (astyle **3.1**, `config/mfem.astylerc`): Allman
   braces, 3-space indent, 80-column soft limit, braces on all `if`/`for`,
   space after keywords, LF, no tabs. — *Enforced* (`tests/scripts/code-style`, CI).
2. No `std::cout` / `std::cerr` in library dirs; use `mfem::out` / `mfem::err`.
   Examples/miniapps may use `std`. — *Enforced* (`make style` greps).
3. Copyright/BSD header on every file; year range `2010-<current>`. — *Enforced* (`repo-check`).
4. Doxygen math as `$..$` / `$$..$$`, never `\f$`. — *Enforced* (`repo-check` "math check").
5. Doxygen must build without errors (`tests/scripts/documentation`).
6. Use `real_t`, not `double`/`float`, except where only one type is possible.
7. All new classes, methods, members, functions get Doxygen comments, incl.
   limitations, assumptions, tparams, return values, and **ownership and
   lifetime**; pointer arguments/returns must say whether ownership is
   transferred or lent.
8. Basic C++; C++17 "judiciously"; new language constructs must be justified.
9. External-library code is `#ifdef MFEM_USE_*`-guarded and changes nothing by default.
10. New examples/miniapps: sample runs at the top work; wired into `makefile`
    and `CMakeLists.txt`, `.gitignore`, `doc/CodeDocumentation.dox`;
    long sample runs prefixed `* `.
11. CHANGELOG for significant changes; INSTALL for new deps/targets.
12. Unit tests: Catch2; tags (class names, `[PartialAssembly]`, special
    `[Parallel]`, `[GPU]`, `[MFEMData]`); no `std::cout`, use `INFO`/`CAPTURE`;
    `GENERATE` instead of nested loops.

Everything below is **not** written down (or only partly, as noted).

---

## 1. Rules ranked by strictness

### Tier A — Always (unwritten, but followed ≥ 95 %)

| # | Rule | Evidence | Exceptions |
|---|---|---|---|
| A1 | **File names are all lower-case**; words glued (`gridfunc.hpp`) or `_`-joined in newer files (`face_map_utils.hpp`). | 589/589 lib files (§3.1) | none |
| A2 | **Parallel twin = `p` + serial file name; `Par` + serial class name.** `pmesh.hpp`/`ParMesh`, `pfespace.hpp`/`ParFiniteElementSpace`. | 13 file pairs, 25 class pairs; 2 `Par*` classes without twin (§3.1, §3.11) | parallel-only code in `hypre.?pp`, `communication.?pp`; `complex_fem.?pp` holds both |
| A3 | **Parallel headers wrap their whole body in `#ifdef MFEM_USE_MPI` … `#endif // MFEM_USE_MPI`.** | 15/18 `p*.hpp`; the other 3 are not parallel or included only from guarded code (§8.3) | — |
| A4 | **Library includes are relative** (`"../linalg/vector.hpp"`); never `<mfem/...>`. | 1 070 vs 0 (§8.2) | — |
| A5 | **Classes are UpperCamelCase.** Element/collection families use a `Family_` prefix: `H1_`, `L2_`, `ND_`, `RT_`, `H1Pos_`, `TMOP_`, `NURBS_` (`ND_TetrahedronElement`, `TMOP_Metric_002`). | ≈ 1 050/1 087 (§3.2) | std-like types (`socketstream`, `iterator`), trait structs in `fem/dfem` |
| A6 | **MFEM's own macros start with `MFEM_`.** | 363/490; the rest are third-party/platform shims (§3.7) | — |
| A7 | **Overriding functions use `override` and drop `virtual`.** | 2 721 vs 21 lines (§8.6) | — |
| A8 | **Operator action is `void Mult(const Vector &x, Vector &y) const`** (input, output, `const` method); same for `MultTranspose`, `AbsMult`. `AddMult(x, y, real_t a = 1.0) const` adds `a*A*x` to `y`. `x.Size()==Width()`, `y.Size()==Height()`. | 130/130 and 59/59 const (§4.1) | — |
| A9 | **Doxygen uses `@`-commands** (`@brief`, `@a`, `@param`, `@note`, `@tparam`), and docs live in the **header**. Refer to arguments with `@a name`. | `@brief` 2 848 vs `\brief` 36; `@a` 2 918 vs `\a` 8; `///` 10 634 in hpp vs 461 in cpp (§7) | a few `\param` blocks (87) |
| A10 | **Error checks use the MFEM macros**, not `assert`/`throw`/`exit`: `MFEM_VERIFY` for conditions a user can trigger (always on), `MFEM_ASSERT` for internal invariants and hot paths (debug only), `MFEM_ABORT` for unreachable/unsupported branches, `MFEM_WARNING` rarely. Messages are streamed (`<< n <<`), no trailing newline, the macro adds file/line/function. | VERIFY 2 344, ASSERT 1 617, ABORT 963 vs `assert(` 138 (contributed `moonolith`) and `throw` 28 (§6). Macro meaning is written only as code comments in `general/error.hpp`. | legacy `mfem_error("Class::Method : …")` 438 — do not add new ones (66 in recent code vs 1 971 VERIFY) |
| A11 | **Indices and sizes are `int`**; global (parallel) indices `HYPRE_BigInt`. `Size()` returns `int`. | 5 928 `int` vs 138 `size_t` params; 18/18 `int Size()` (§8.6) | `size_t` in memory manager, byte counts |
| A12 | **`double` appears only at interfaces to external libraries** (gslib, hiop, SUNDIALS, file formats). | 0 `double` in e.g. `fem/bilininteg.cpp`; bulk in `fem/gslib*`, `linalg/hiop`, `linalg/sundials` (§8.6) | partially *written* (CONTRIBUTING says use `real_t`) |
| A13 | **Examples follow a fixed template**: banner `// MFEM Example N`, `Compile with:`, `Sample runs:`, optional `Device sample runs:`, `Description:`; `OptionsParser`; numbered step comments `// 1. Parse command-line options.`; `using namespace std; using namespace mfem;`; parallel ones call `Mpi::Init(); Hypre::Init();`; files `exN.cpp` / `exNp.cpp`. | 79/79, 79/79, 77/79, 79/79, 41/41 (§9) | — |
| A14 | **Boolean command-line flags come in pairs** `-x`/`-no-x` with long forms `--x`/`--no-x`. Standard flags: `-m --mesh`, `-o --order`, `-vis/-no-vis --visualization`, `-d --device`, `-pa --partial-assembly`, `-fa`, `-ea`, `-sc --static-condensation`, `-rs --refine-serial`, `-rp --refine-parallel`, `-dt --time-step`, `-tf --t-final`, `-vs --visualization-steps`, `-s --ode-solver`, `-p --send-port`, `-visit`, `-paraview`. Long options are `--kebab-case`. | 206 `-vis`; 178 `-o`; 156 `-m`; 3 long options with one dash (§9) | `-p` also used for `--problem` (≈ 37) |
| A15 | **Unit test files are `tests/unit/<libdir>/test_<topic>.cpp`**, include `"mfem.hpp"` (+ `"unit_tests.hpp"`), and every `TEST_CASE` has at least one tag. | 159/162, 160/162, 592/599 (§10) | helper sources |
| A16 | **Parallel tests live in the same file as the serial ones, under `#ifdef MFEM_USE_MPI`, tagged `[Parallel]`.** | 51/52 files (§10) | — |
| A17 | **Device loops use `mfem::forall` / `forall_2D` / `forall_3D`** with `MFEM_HOST_DEVICE` lambdas; data access through `Read()`/`Write()`/`ReadWrite()` (device) or `HostRead()`… (host), multi-dim views via `Reshape(…)`. The old `MFEM_FORALL` macros are not used in new code. | forall 522 vs MFEM_FORALL 8 (§8.5) | — |

### Tier B — Mostly (75–95 %)

| # | Rule | Evidence | Counterexamples |
|---|---|---|---|
| B1 | **Methods and free functions are UpperCamelCase** (`GetElementDofs`, `ParMult`, `CalcInverse`). Variants get an `_X` suffix: `AddMultPA_2D`, `AssembleDiagonalPA_C0_3D`. Internal helper next to a public twin gets a trailing `_` (`BuildDofToArrays_`). | methods 88 % pure + 4.5 % `_` variants; free functions 85 % + 5 % (§3.3–3.4) | lower-case for STL-compatible API (`begin`, `end`, `size`, `append`), `forall`, `mfem_error`, `hypre_*` extensions, socket streams |
| B2 | **Accessor prefixes**: `Get…` (715 names), `Set…` (377), `Is…` (46), `Has…` (11), `Use…` = switch a mode on (`UseDevice`, `UseExternalData`), `Owns…`/`Uses…` = query, `Enable…/Disable…`. Counts are `GetN<X>` (`GetNE`, `GetNV`, `GetNBE`, `GetNDofs`, `GetVSize`) or, newer, `GetNum<X>`. | §3.10 | `NumRows()`/`NumCols()` without `Get`; both `GetNFaces` and `GetNumFaces` on `Mesh` |
| B3 | **`Get…Dofs` names are built as** `Get` + entity (`Element`, `BdrElement`, `Face`, `Edge`, `Vertex`, `Patch`) + optional `Interior` + optional `V` (vector dofs) + `Dofs`; true dofs use `True`/`T` (`GetEssentialTrueDofs`, `GetTrueDofs`), local dofs `L` (`CopyTDofsToLDofs`). | ≈ 60 names (§3.10) | `GetBoundaryTrueDofs` vs `GetBdrElementDofs` (`Bdr` 72 vs `Boundary` 21) |
| B4 | **Argument order: inputs, then outputs (non-const ref), then defaulted options.** `AssembleElementMatrix(const FiniteElement &el, ElementTransformation &Trans, DenseMatrix &elmat)`; `GetEssentialTrueDofs(const Array<int> &bdr_attr_is_ess, Array<int> &ess_tdof_list, int component = -1)`. Mixed (two-space) methods take **trial before test** and get a `2` suffix (`AssembleElementMatrix2`). | §4.2 | **`VectorCoefficient::Eval(Vector &V, T, ip)` and `MatrixCoefficient::Eval(DenseMatrix &K, T, ip)` put the output first** (38 decls). Follow the base class you override. |
| B5 | **Outputs are returned through non-const references**; return values are used for scalars, for references/pointers to members, and for new objects. Free functions that build a sparse/operator object return a raw **owning** pointer (`SparseMatrix *Transpose(const SparseMatrix &)`, `RAP`, `Mult`). Newer code sometimes returns `std::unique_ptr` (22 functions). | §4.2, §5 | — |
| B6 | **Required, borrowed objects are passed by reference; pointers mean optional (`= nullptr`/`NULL`) or ownership transfer.** `DiffusionIntegrator(Coefficient &q, const IntegrationRule *ir = nullptr)`; `AddDomainIntegrator(BilinearFormIntegrator *bfi)` "Assumes ownership". Integrators keep a non-owning pointer to the coefficient. | `FiniteElement &` 269 vs `*` 5; `ElementTransformation &` 277 vs 2 (§4.4) | historic pointer ctors: `BilinearForm(FiniteElementSpace *f)`, `GridFunction(FiniteElementSpace *f)`, `ParGridFunction(ParFiniteElementSpace *pf)` |
| B7 | **Ownership is a `bool` flag next to the pointer, and the doc comment says who owns.** Flag names start with `own` (`own_A`, `ownA`, `own_data`, `owns_blocks`), query `Owns…()`. Pointer + `bool own` default varies (true 12, false 10, none 61) — always read the signature. | 129 `bool own…` params; 91 "takes/assumes ownership" + 255 "not owned" comments (§5) | naming of the flag itself is Mixed (`own_A` vs `ownA` vs `owner`) |
| B8 | **Large objects are not freely copyable.** Copy is either explicit and deep with a flag (`explicit Mesh(const Mesh &, bool copy_nodes = true)`), or disabled (copy-assign `= delete` on `Mesh`, `FiniteElementSpace`; old style private undeclared copy ctor on `BilinearForm`). Move is provided only for value-like classes (`Vector`, `Array`, `DenseMatrix`, `Memory`, `Mesh`, `ParMesh`). | §5 table | new code prefers `= delete` (6 vs 22 old idiom) |
| B9 | **Options are set by setters after construction** (`SetRelTol`, `SetMaxIter`, `SetPrintLevel`, `SetPreconditioner`, `SetOperator`, `SetIntRule`, `SetAssemblyLevel`), while what is needed to exist goes into the constructor. | `linalg/solvers.hpp:238-319` (§4.1) | — |
| B10 | **After a mesh/space change, call `Update()` in dependency order** (`fes.Update(); x.Update(); a.Update();`); objects detect staleness via `GetSequence()`. | §4.6 | — |
| B11 | **`Array<T>` is the default container**; `std::vector` appears in mesh internals, dfem and new utilities. | 5 364 vs 613 (§8.6) | dfem: 26 `Array<` vs 73 `std::vector` |
| B12 | **Kernels**: `template <int T_D1D = 0, int T_Q1D = 0>` + `const int D1D = T_D1D ? T_D1D : d1d;` + `MFEM_VERIFY(D1D <= DeviceDofQuadLimits::Get().MAX_D1D, "")`; dispatched with `MFEM_REGISTER_KERNELS` / `Specialization<…>::Add()`. Files: `fem/integ/<form>integ_<name>_{pa,ea,mf}.cpp` + `<…>_kernels.hpp`; kernel helpers in `namespace internal`. Methods get assembly-level suffixes `AssemblePA`, `AddMultPA`, `AssembleDiagonalPA`, `AssembleEA`, `AssembleMF`, `AddMultMF`. | 347 idiom uses, 62 registrations (§8.5, §3.10) | older kernels with hand-written `switch ((D1D << 4) \| Q1D)` dispatch (8 files) |
| B13 | **Header guard `#ifndef MFEM_<NAME>` / `#define MFEM_<NAME>`** (often the file name, sometimes with `_HPP`). | 259/295 `MFEM_…`; 25 `#pragma once` (fem/dfem, fem/integ, fem/tmop) (§8.1) | `#pragma once` is spreading in new kernel dirs |
| B14 | **Header include order**: `"../config/config.hpp"` first, then MFEM headers, then system headers. | 268 local-then-system vs 8 reverse; config first in 145/295 (§8.2) | in a `.cpp` the first include is Mixed: own header 110/290, shared `../pa.hpp`-style 39, `config.hpp` 34, umbrella 31 |
| B15 | **User-facing headers are listed in the umbrella header** (`fem/fem.hpp`, `linalg/linalg.hpp`, `mesh/mesh_headers.hpp`, `mfem.hpp`); internal ones (`_ext`, `_kernels`, `kernel_dispatch.hpp`, `t*.hpp` templates) are not. | fem 46/70, linalg 38/48, mesh 18/26 (§8.2) | — |
| B16 | **Pointer/reference sign binds to the name**: `Vector &x`, `Mesh *mesh`. Not enforced by astyle. | 91–93 % (§2) | `T* p` in some newer files |
| B17 | **`using namespace std` never at header scope.** | 0 in headers at file scope (§8.4) | — |
| B18 | **Getters are `const` methods**; often in pairs (const/non-const). const is shallow: `GetMesh() const` returns `Mesh *`. | 76 % of one-line `Get*` decls const (§4.3) | — |
| B19 | **Close namespaces with `} // namespace mfem`**. | 383 vs 206 plain (§8.4) | — |
| B20 | **Overrides are not re-documented**; the base class carries the doc. New non-override API is documented. | 33 % vs 70 % documented (§7) | the written rule asks for docs on *all* new methods — in review, ask for docs on new non-override API, accept missing docs on plain overrides |
| B21 | **Deprecate with `MFEM_DEPRECATED`** plus a comment pointing to the replacement (`/// (@deprecated) Use …`). | 89 uses (§7) | — |
| B22 | **Unit test names are short English phrases with spaces** (`"Mass Boundary Diagonal PA"`); tags are **class or feature names in UpperCamel** (`[NCMesh]`, `[PartialAssembly]`). Use `SECTION` and `GENERATE` for variants; `INFO`/`CAPTURE` for context; tolerances explicit (`REQUIRE(err < tol)`), `Approx` rare. | 477/599 with spaces; 180/223 tags UpperCamel (§10) | partly *written* (README) |
| B23 | **Template parameters**: `template <typename T>` (space, `typename`); type params single capital (`T`), integer params ALL_CAPS (`DIM`, `VDIM`), with `T_` prefix when a runtime twin exists (`T_D1D` vs `d1d`). | §3.6 | `fem/dfem` uses lower-case and `class` |
| B24 | **Kernel-local sizes are capitals** (`NE`, `NQ`, `D1D`, `Q1D`, `VDIM`); outside kernels lower-case (`ne`, `nq`, `vdim`). | §3.9 | — |

### Tier C — Mixed (no rule; follow the surrounding file)

| # | Topic | What you see | Evidence |
|---|---|---|---|
| C1 | **Data member names** | snake_case 43 %, single lower word 26 %, upper/maths (`A`, `Minv`, `NumOfElements`) 17 %, lowerCamel 8 %, trailing `_` 4 %, `m_` 0.4 %. **No member prefix/suffix.** Maths symbols for matrices/operators are capitalised. | §3.5 |
| C2 | `NULL` vs `nullptr` | 2 387 vs 901 in total; newer code favours `nullptr` (806 vs 499 in recent lines). Recommend `nullptr` in new code, don't churn old. | §8.6 |
| C3 | Raw `new`/`delete` vs `std::unique_ptr` | 1 883 `new` vs 248 `unique_ptr`; nearly all `unique_ptr` is recent. Both accepted; new members increasingly `std::unique_ptr`. | §5 |
| C4 | Enum style | classic class-wrapped `enum Type { ALL_CAPS }` (`Geometry::Type`, `Ordering::Type`, `BasisType`) vs `enum class` (`AssemblyLevel`, `FaceType`); values ALL_CAPS 68 %, CamelCase 19 %. | §3.8 |
| C5 | Error-message style | first letter upper 66 %, lower 34 %; ending `.` 17 %, `!` 10 %, none most; empty message `""` in 25 % of VERIFY/ASSERT. No rule; a non-empty, specific message is better and common in new code. | §6 |
| C6 | Abbreviations of FE objects | `fes` (lib) vs `fespace` (examples); `Trans`/`Tr`/`T` for `ElementTransformation`; `el`/`fe` for `FiniteElement`. Fixed ones: `fec`, `ir`, `ip`, `elmat`, `elvect`, `elfun`, `pmesh`, `pfes`, `ess_tdof_list`, `ess_bdr`, `vdim`/`sdim`/`dim`. | §3.9 |
| C7 | Device-view names | `Reshape` targets: upper 935 / `d_x` 144 / lower 533; `Read()` results `d_` 217 / upper 211 / other 337. | §8.5 |
| C8 | `auto` | heavy in kernels and dfem (`const auto X = Reshape(…)`), rare in classic code. | §8.6 |
| C9 | C-style vs `static_cast` | 449 vs 390. | §8.6 |
| C10 | `#endif` comments | only 351/2 865 `#endif` have a comment; the `MFEM_USE_*` ones usually do. | §8.3 |
| C11 | `Bdr`/`Boundary`, `GetN`/`GetNum` | `Bdr` 72 vs `Boundary` 21 in method names; `GetN<X>` vs `GetNum<X>`. Match the sibling API you extend. | §3.10 |

---

## 2. Short glossary of names

| name | meaning |
|---|---|
| `fes`, `fespace` / `pfes` | `FiniteElementSpace` / `ParFiniteElementSpace` |
| `fec` | `FiniteElementCollection` |
| `mesh` / `pmesh` | `Mesh` / `ParMesh` |
| `gf`, `x`, `u` | `GridFunction` (solution) |
| `ir`, `ip` | `IntegrationRule`, `IntegrationPoint` |
| `Trans`, `Tr`, `T` | `ElementTransformation` |
| `el`, `fe` | `FiniteElement` |
| `elmat`, `elvect`, `elfun` | element matrix, element vector, element input dofs |
| `dofs` / `vdofs` | scalar dofs / vector dofs (all `vdim` components) |
| `ldof`, `tdof`, `ltdof`, `edof` | local dof, true dof, local true dof, element dof |
| `ess_bdr` | marker (0/1) over boundary attributes, size `bdr_attributes.Max()`, index `attr-1` |
| `ess_tdof_list` | list of essential true-dof indices |
| `*_marker` vs `*_list` | 0/1 array indexed by attribute−1 vs list of indices (`FiniteElementSpace::MarkerToList`, `ListToMarker`) |
| `NE`, `NQ`, `ND`, `D1D`, `Q1D` | #elements, #quad points, #dofs, 1D dofs, 1D quad points (kernels) |
| `vdim`, `sdim`, `dim` | vector dimension, space dimension, reference dimension |
| `nbr`, `face_nbr` | data of face-neighbour (ghost) elements in parallel |
| `PA`/`EA`/`FA`/`MF` | partial / element / full assembly, matrix-free |
| `_ext` | device "extension" of a form for an assembly level (`PABilinearFormExtension`) |
| `Par…`, `Parallel…` | parallel class twin; parallel verb on a parallel object (`ParallelAssemble`) |
| `Hypre…` | wrapper of a hypre object/solver |

---

## 3. Checklist for the branch review

Use this order; first items are cheapest to check.

1. `make style` clean; no `cout`/`cerr` in lib; copyright header; no `\f$`. (Written/enforced.)
2. `real_t` everywhere except external interfaces. (A12)
3. New files: lower-case name; `p` prefix for parallel twin; guard
   `MFEM_<NAME>`; relative includes; config first; added to makefile, CMake,
   and the umbrella header if user-facing. (A1–A4, B13–B15)
4. New classes UpperCamel, methods UpperCamel with `Get/Set/Is/Has/Use`
   prefixes; `Par` twin naming. (A2, A5, B1–B3)
5. `override` without `virtual`; `Mult(const Vector&, Vector&) const`. (A7, A8)
6. Signatures: inputs → outputs (non-const ref) → defaulted options; references
   for required borrowed objects; pointers only for optional/ownership; ownership
   stated in the doc comment; `bool own…` flag if ownership is optional. (B4–B7)
7. Errors through `MFEM_VERIFY` (user-reachable) / `MFEM_ASSERT` (internal,
   hot) / `MFEM_ABORT`; no new `mfem_error`, `assert`, `throw`. Non-empty
   messages preferred. (A10, C5)
8. Doxygen in the header, `@brief`/`@a`/`@param`, `$..$`; new non-override
   API documented incl. ownership. (A9, B20, written #7)
9. Device code: `mfem::forall`, `Read/Write`, `Reshape`, `MFEM_HOST_DEVICE`;
   kernel template idiom and `MFEM_REGISTER_KERNELS` if specialised. (A17, B12)
10. `int` sizes, `Array<T>`, `nullptr` in new code; `std::unique_ptr` acceptable. (A11, B11, C2, C3)
11. Copy policy of new big classes: delete copy-assign or make copying explicit. (B8)
12. Tests: `tests/unit/<dir>/test_<topic>.cpp`, tagged, `[Parallel]` cases under
    `#ifdef MFEM_USE_MPI` in the same file; examples/miniapps follow the
    template and flag names. (A13–A16, B22)

---

## 4. Limits of this study

- Regex counts, no AST. Multi-line declarations are often missed; comments
  are sometimes counted. Proportions are reliable to about ±10 %.
- Only `master` of the user's fork (`b4e31481f`), which tracks upstream
  `mfem:master`. Upstream may already have moved on some Mixed items.
- I did not read review comments on upstream PRs (not available offline), so
  rules that reviewers enforce only by habit are inferred from code, not from
  reviewer statements.
- `fem/dfem` (new, heavily templated, C++17) is an outlier on almost every
  naming/feature metric; I excluded it from several counts and note where.
