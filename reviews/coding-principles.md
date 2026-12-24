# Does MFEM follow the classic design principles, and should it?

Based on `master` at `b4e31481f`. Evidence and counts are in
[`coding-principles-evidence.md`](coding-principles-evidence.md) (§E1–E7);
the naming/style survey on branch `review-mfem-conventions` is reused where
noted. Counts are regex-based (±5–10 %).

**How sure am I.** The numbers and file:line facts are checked. The grades
and the "should" parts are my opinion; I mark the weaker ones.

**Choice of principles.** Item 6 asks for "the two usually listed next to
SOLID". I chose **DRY and KISS** (with YAGNI), the pair most often named
together with SOLID in textbooks and course notes. For item 7 I chose five:
**const-correctness, zero overhead, explicit ownership, fail fast / design by
contract, least astonishment**. I left out the Law of Demeter: in a FEM code
chains like `fes->GetMesh()->GetElement(i)` follow the maths and a "fix"
would add many forwarding methods; I judged it the least useful here.

Grades: **A** = applied almost everywhere, deliberate; **B** = usual, with
known exceptions; **C** = partly, mixed; **D** = rarely / often violated.

---

## 1. The principles one by one

### 1.1 Rule of three / five / zero

*Definition.* If a class needs a user-written destructor, copy constructor or
copy assignment, it needs all three (C++11: plus the two moves); a class that
owns no resource directly should declare none of them ("rule of zero").
Sources: [cppreference, "The rule of three/five/zero"](https://en.cppreference.com/w/cpp/language/rule_of_three);
C++ Core Guidelines C.20/C.21; term coined by Marshall Cline (1991).

*In MFEM (§E1).* 70 % of classes have the rule-of-zero shape. But of 243
classes with a non-trivial destructor, **203 declare no copy operations**,
and 100 of those hold raw pointers. I compiled copies of
`TripleProductOperator`, `ProductOperator`, `NonlinearForm`,
`DenseMatrixInverse` and `H1_FECollection` — all compile, and their
destructors `delete` members, so a copy of an owning instance double-deletes.
`Operator` allows slicing assignment. The core value types (`Vector`,
`Array`, `Mesh`) do follow the rule of five. In practice users rarely copy
solvers or forms, which is why this has not hurt much.

*Should.* **More strictly**, cheaply. Deleting copy in a few base classes
(`Operator`, `Integrator`/`NonlinearFormIntegrator`, `FiniteElementCollection`;
`Coefficient` only after checking user impact, since small coefficients are
plausibly copied by value) closes most holes at once with no runtime cost and no GPU
impact. Risk: user code that copies such objects stops compiling — that code
is almost always a latent bug, but it is a break and needs a CHANGELOG line
(see open question 1).

### 1.2 RAII

*Definition.* Tie each resource to an object's lifetime: acquire in the
constructor, release in the destructor, so release happens on every exit path.
Sources: Stroustrup, *The C++ Programming Language*; C++ Core Guidelines R.1.

*In MFEM (§E2).* All real resources are wrapped in classes with destructors
(`Vector`, `Array`, hypre objects, `Mpi`). Inside classes, ownership is
mostly a raw pointer + `bool own` + a hand-written `delete` (2 218 `new`,
1 204 `delete` vs 248 `unique_ptr`). `Memory<T>` is deliberately *not* RAII
(trivially copyable handle for device lambdas, `general/mem_manager.hpp:283`)
— a good, documented exception. New code moves to `unique_ptr`.

*Should.* **Somewhat more strictly for members; keep `Memory<T>` as is.**
Device kernels need trivially copyable handles, so RAII belongs one layer up,
as MFEM already does. Converting owning members to `std::unique_ptr` costs
nothing at run time and also fixes most of 1.1 automatically (unique_ptr
members make the class move-only). Exception safety only matters in
`MFEM_USE_EXCEPTIONS` builds, so this is a quality issue, not a crisis.

### 1.3 A library has no policy (mechanism, not policy)

*Definition.* A library supplies mechanisms; decisions such as "stop the
program", "print this", "configure the machine" belong to the application.
Source: E. S. Raymond, [*The Art of Unix Programming*, Rule of Separation](https://www.catb.org/esr/writings/taoup/html/)
("separate policy from mechanism"). C++ Core Guidelines E.2/E.26 add: report
errors to the caller; fail fast only if you cannot.

*In MFEM (§E3).*
- Errors: in the default build every failed check calls `MPI_Abort` +
  `abort()` (`general/error.cpp:157-185`); throwing is opt-in at *build* time
  (`MFEM_USE_EXCEPTIONS=NO` by default). Only one `exit` in library code
  (`OptionsParser::ParseCheck`, a driver helper — acceptable).
- Printing: well handled — `std::cout` is banned, all output goes through
  redirectable `mfem::out`/`mfem::err`. But hypre preconditioners print by
  default (`HypreBoomerAMG`, `HypreAMS`, `HypreADS`: print level 1) while
  MFEM's own solvers are silent; drivers call `SetPrintLevel(0)` 131 times.
  A few unconditional prints remain (`mesh/mesh.cpp:6387`).
- Global state: one `Device`, one `MemoryManager`, `Hypre::Init` sets hypre
  global options. These follow from the hardware/MPI/hypre model, are
  documented, and can be changed afterwards.

*Should.* **More strictly on errors and print defaults; as is on global
state.** The users are scientists running MPI jobs, where abort-on-error is
often what they want — but MFEM is also embedded in larger codes
(e.g. multiphysics frameworks, Python bindings) that need to recover. The
mechanism exists; the policy (abort) is just baked in at build time.
Suggestion: make throwing the default when the build supports exceptions,
or make the action switchable at run time in every build; make hypre
wrappers silent by default like MFEM's own solvers (behaviour change: needs a
CHANGELOG note). Singletons for device/MPI are the right trade-off for GPU
and MPI programs; I would not change them. *Confidence: medium — changing
the error default affects every user and deserves a maintainer decision.*

### 1.4 Composition over inheritance

*Definition.* Prefer building behaviour by holding objects with a narrow
interface over inheriting an implementation. Sources: Gamma et al.,
*Design Patterns* (1994), "favor object composition over class inheritance";
Sutter & Alexandrescu, *C++ Coding Standards* (2004), item 34.

*In MFEM (§E4).* Both styles are strong. Composition is the backbone of the
user API: forms hold integrators (88 `Add…Integrator`), integrators hold
coefficients, solvers hold operators and preconditioners, `BilinearForm`
delegates assembly levels to an `ext` object. Inheritance is also heavy:
72 % of classes have a base, chains up to depth 5, and data classes inherit
implementations: 14 classes derive from `Vector` (`GridFunction`,
`LinearForm`, …), `BilinearForm` from `Matrix`, `Par*` from serial classes.

*Should.* **As it does for the existing API; prefer composition in new
code.** `GridFunction` *is* used as a `Vector` in millions of user lines;
changing that is out of the question and the convenience is real. The cost
shows up as LSP problems (1.5). For new families (e.g. new data holders) a
`has-a Vector` with an accessor is safer. Interface inheritance from
`Operator`/`Coefficient`/`Integrator` is exactly right.

### 1.5 SOLID

*Definitions.* Source for the set: R. C. Martin, *Design Principles and
Design Patterns* (2000); acronym later (≈2004, M. Feathers).
- **SRP**: a class should have one reason to change.
- **OCP**: open for extension, closed for modification (B. Meyer, 1988).
- **LSP**: code that uses a base must work with any subtype (Liskov & Wing,
  1994).
- **ISP**: clients should not depend on methods they do not use.
- **DIP**: depend on abstractions, not concretions.

*In MFEM (§E5).*

| | observed | grade |
|---|---|---|
| SRP | Small abstractions are focused (`Coefficient`: 11 methods). Central classes are very large: `Mesh` ≈ 430 methods, 16 k lines .cpp; `GridFunction` ≈ 165; `FiniteElementSpace` ≈ 203. | C |
| OCP | User extension by subclassing works without touching the library (coefficients, integrators, solvers, elements). Device kernels need library edits per order (registry/switch); 566 `dynamic_cast`, 34 switches on type. | B |
| LSP | 30 virtual defaults in library headers (e.g. `Operator::MultTranspose`) and 44 integrator base methods just abort; direct solvers accept any `Operator` but need a `SparseMatrix`; `BilinearForm::Elem` crashes with PA; `ParMesh::GetBoundingBox` hides the non-virtual `Mesh` one (local vs global result via `Mesh &`). | C |
| ISP | Fat bases: `BilinearFormIntegrator` 29 own virtuals (one per assembly level × operation), `Operator` 24, `GridFunction` 63. | C/D |
| DIP | Solvers depend on `Operator`, forms on integrators, integrators on `Coefficient` — clean. Forms depend on concrete `FiniteElementSpace`, parallel code on hypre types. | B |

*Should.*
- **SRP: as is, plus no further growth.** Splitting `Mesh` would break the
  API used everywhere. Put new functionality in free functions or helper
  classes (as `mesh/submesh`, `fem/lor` already do).
- **OCP: as is.** Kernel specialisation by editing tables is a deliberate
  performance choice (GPU compile-time sizes); a runtime fallback already
  exists.
- **LSP: more strictly — the most useful SOLID gap to close.** Abort-by-
  default virtuals are a reasonable trade for an extensible numerical API, but
  callers need a way to *ask* before calling (capability queries, like the
  existing `SupportsCeed()`), and hidden non-virtual twins in `Par*` classes
  should be made virtual or renamed. Unchecked nulls (`BilinearForm::Elem`)
  should get a `MFEM_VERIFY`.
- **ISP: as is, with care.** Fat integrator interfaces are the price of one
  integrator object supporting all assembly levels, which users like. A
  split per assembly level would double the class count. *Low confidence that
  a different design would be better overall.*
- **DIP: as is.** Abstracting hypre away would cost a lot for little gain.

### 1.6 DRY, KISS, YAGNI

*Definitions.* DRY: every piece of knowledge has one authoritative
representation (Hunt & Thomas, *The Pragmatic Programmer*, 1999). KISS: keep
designs as simple as possible (US Navy / Kelly Johnson, 1960s). YAGNI: do not
build features before they are needed (Extreme Programming, Beck/Jeffries).

*In MFEM (§E6).* 8.9 % of library lines lie in a 10-line window that is
repeated elsewhere; `fem/` 12.6 %, the rest ≤ 4 %. The duplication is
concentrated in device kernels (136 functions exist as `…2D`/`…3D`,
`hcurl` vs `hcurlhdiv` kernels share 200 windows), finite-element tables, and
serial/parallel twins (`transfermap.cpp`/`ptransfermap.cpp` 222/257 lines).
KISS: 50 build options, 14 `Mesh` constructors + 10 factories, two kernel
dispatch systems, heavy metaprogramming in the new `fem/dfem`. YAGNI: little
speculative code is visible; the opposite pressure dominates — 89 deprecated
APIs kept for compatibility.

*Should.*
- **DRY: as is in kernels, more strictly elsewhere.** Hand-written 2D/3D
  kernels are usually *faster* and easier for GPU compilers than a generic
  version; this duplication is paid for performance. Serial/parallel twin
  code (transfer maps, examples aside) and FE table code could share more.
- **KISS: more strictly for user-facing API.** Users are scientists; the
  more ways to build a mesh or pick an assembly level, the more they must
  learn. Two kernel dispatch systems should converge on one (the registry).
- **YAGNI: as is.** The real issue is removal of old API, not speculative new
  API.

### 1.7 Extra principles

| principle | definition (source) | observed | should |
|---|---|---|---|
| **Const-correctness** | Mark what does not change as `const` (C++ Core Guidelines Con.1–Con.4). | `Mult … const` everywhere; getters 76 % const; const is shallow (`Mesh *GetMesh() const`); 639 `mutable` (work vectors), 291 `const_cast`. **B** | As is. `mutable` work vectors are the standard way to keep `Mult` const; deep const would break the API. Avoid new `const_cast`. |
| **Zero overhead** | "What you don't use, you don't pay for; what you do use, you couldn't hand-code better" (Stroustrup, *Design and Evolution of C++*, 1994). | Optional libraries compile-time; `MFEM_ASSERT` free in release; PA kernels templated per size; legacy assembly pays a virtual `Coefficient::Eval` per point; `Vector` has a vtable. **A/B** | As is. Hot paths (PA/device) already follow it; legacy path cost is acceptable. |
| **Explicit ownership** | Make it visible who owns and deletes each object (C++ Core Guidelines R.3, R.20, I.11). | Written rule (CONTRIBUTING); 129 `bool own` params; 346 ownership comments; but defaults differ (`true` 12, `false` 10) and raw owning returns (`Transpose`, `RAP`). **B** | More strictly in new API: return `std::unique_ptr` from factories, take `unique_ptr` for ownership transfer; keep the old raw-pointer API. |
| **Fail fast / design by contract** | Check pre-conditions at the interface and stop at the first violation (B. Meyer, *Object-Oriented Software Construction*; Core Guidelines I.6, E.26). | 2 344 always-on `MFEM_VERIFY`, 1 617 debug `MFEM_ASSERT`; 25 % empty messages; a few unchecked nulls. **A** | As is, plus non-empty messages and checks where a null can reach users. |
| **Least astonishment** | A component should behave as its users expect (Cowlishaw; widely used in API design guides). | Mostly predictable naming [conv]. Surprises: `ParMesh::GetBoundingBox` via `Mesh &`; hypre prints, MFEM doesn't; ownership defaults differ; `Vector = scalar`; implicit `Array<T>`→`T*`. **C** | More strictly; most fixes are small (virtual, defaults, docs). |

---

## 2. Ranking 1 — observed (most strictly applied first)

| # | principle | grade | one-line reason |
|---|---|---|---|
| 1 | Fail fast / design by contract | A | ~4 900 checks, always-on VERIFY at user inputs, debug ASSERT in hot paths. |
| 2 | Zero overhead | A/B | Compile-time options and templated device kernels; only the legacy path pays virtual calls. |
| 3 | DIP | B | Solvers/forms/integrators depend on `Operator`/`Integrator`/`Coefficient`. |
| 4 | Const-correctness | B | `Mult const` universal; const is shallow and propped up by `mutable`. |
| 5 | Explicit ownership | B | Written rule, flags and docs everywhere; defaults and raw owning returns inconsistent. |
| 6 | OCP | B | Users extend by subclassing; device kernels and type switches need edits. |
| 7 | Composition over inheritance | B/C | Composition for user API, but deep chains and data-inheritance (`GridFunction : Vector`). |
| 8 | RAII | C | Resources wrapped, but owning members are raw `new`/`delete` (2 218 vs 248 `unique_ptr`). |
| 9 | YAGNI | B/C | Little speculative code; much retained legacy API (89 deprecated). |
| 10 | No policy in the library | C | Printing well abstracted; aborts the process by default; hypre prints by default. |
| 11 | DRY | C | 8.9 % repeated lines (12.6 % in `fem/`), mostly kernels and twins. |
| 12 | SRP | C | Focused small abstractions; huge `Mesh`/`GridFunction`/`FESpace`. |
| 13 | LSP | C | Abort-by-default virtuals, type-restricted `SetOperator`, hidden non-virtual twins. |
| 14 | Least astonishment | C | A handful of real traps (bounding box, print defaults, ownership defaults). |
| 15 | KISS | C/D | Many options, constructors, two dispatch systems, heavy templates in dfem. |
| 16 | ISP | C/D | Fat `Integrator`/`Operator`/`GridFunction` interfaces. |
| 17 | Rule of three/five/zero | D | 203 of 243 classes with a real destructor leave copy unaddressed; copies compile and double-delete. |

## 3. Ranking 2 — recommended (how strictly MFEM should apply each)

| # | principle | target | main argument | gap |
|---|---|---|---|---|
| 1 | Fail fast / DbC | strict | Wrong numerics silently are worse than a crash; checks are cheap outside kernels. | small |
| 2 | Rule of three/five/zero | strict | Memory-safety bug class; fix is free at run time. | **large** |
| 3 | Zero overhead | strict | Performance is MFEM's reason to exist, esp. on GPUs. | small |
| 4 | Explicit ownership | strict | Users write drivers with many objects; ownership mistakes are the top crash cause. | medium |
| 5 | RAII | strict for new code, keep `Memory<T>` as handle | Removes leaks and most rule-of-three bugs; GPU handles stay trivially copyable. | **large** |
| 6 | LSP | fairly strict | Users program against bases (`Operator &`, `Mesh &`); surprises there are expensive. | **large** |
| 7 | No policy in the library | fairly strict | MFEM is embedded in bigger codes and Python; they need to recover and control output. | **large** |
| 8 | Least astonishment | fairly strict | Users are scientists, not C++ experts. | medium |
| 9 | Const-correctness | as now | Shallow const + `mutable` is the pragmatic standard for operators. | none |
| 10 | DIP | as now | Already good; abstracting hypre is not worth it. | none |
| 11 | KISS | stricter for user API, relaxed for kernels | Simple drivers matter more than simple internals. | medium |
| 12 | OCP | as now | Kernel tables are a deliberate GPU trade-off. | none |
| 13 | Composition over inheritance | new code only | Old `is-a Vector` API is too widely used to change. | small |
| 14 | DRY | relaxed in kernels, stricter elsewhere | Kernel duplication buys speed; twin code does not. | medium |
| 15 | SRP | stop growth only | Splitting `Mesh` would break everybody. | medium |
| 16 | YAGNI | as now | Problem is old API, not speculative new API. | none |
| 17 | ISP | as now | Fat integrator interface is the price of "one integrator, all assembly levels". | none |

### Concrete suggestions for the biggest gaps (no code)

1. **Rule of three.** Delete copy construction and copy assignment in the
   polymorphic bases `Operator`, `NonlinearFormIntegrator`/`Integrator`,
   `FiniteElementCollection` (later `Coefficient`; keep move where useful). Then fix
   what fails to compile in the library, examples and tests. Add a CI or
   clang-tidy check (`cppcoreguidelines-special-member-functions`) for new
   classes.
2. **RAII.** Policy for new code: owning members are `std::unique_ptr`; new
   factories return `std::unique_ptr`; old raw-pointer setters stay. Convert
   classes opportunistically when they are touched (e.g. `TMOP_Integrator`
   with 20 raw pointers, `NonlinearForm`).
3. **LSP.** Make `Mesh::GetBoundingBox`/`GetCharacteristics` (and the other
   names that `Par*` classes hide) virtual or document the trap; add
   capability queries next to abort-by-default virtuals
   (e.g. "supports transpose", "supports PA"); add `MFEM_VERIFY` for `mat`
   in `BilinearForm::Elem`/`Inverse`.
4. **No policy.** Make the error action selectable at run time in all builds
   (throw when exceptions are compiled in), and consider making exceptions the
   default in the CMake build; give the hypre wrappers `print_level = 0` by
   default, matching `IterativeSolver`; route remaining unconditional prints
   through a print level.
5. **Least astonishment / ownership.** Document in one place which
   constructors take ownership by default, and use one default for new API.

---

## 4. Limits of this review

- Regex counts, not a C++ parser; templates and macros make some numbers
  rough (marked in the evidence file).
- The double-delete in 1.1 is shown by compiling and reading the destructor,
  not by running it.
- I did not measure the runtime cost of any suggestion; the "no cost" claims
  for deleting copies and `unique_ptr` members are standard C++ knowledge, not
  benchmarks.
- I did not survey user codes, so the "users rarely copy solvers" claim is an
  assumption.
