# Review: radaptive
Base: tudship @ ac3e59fb1 (the same base as mfem/rbvms-ls-hdiv-dev, not on top of it);
own commits: 3 (a9c6111b9 "Get Laplacian of a GF" (library), 130620c15 "Add radaptive
run app", 1714d0d5c "prevent size error" (library)); size: 7 files, +718/-0.
Purpose: a research app for r-adaptivity. It moves the mesh by an elasticity
solve that a Poisson residual drives. It also adds the library function
`GridFunction::GetLaplacian` and a resize in `FiniteElement::CalcPhysDShape`.
Verdict: needs work. The library additions have a component-indexing bug and
do not follow MFEM rules. The app is work in progress (copied ex2 banner,
wrong README, test runs 1100 iterations).
Counts: bug 2, should fix 6, nit 5

## Bugs
### B1. `GetLaplacian` reads the wrong component of vector fields  (confidence: high; verified: by reading `FiniteElementSpace::DofsToVDofs`)
`fem/gridfunc.cpp:480-485 @a9c6111b9`, `fem/gridfunc.hpp:277-282`.
- The header declares `int comp = 0` (0-based, like `GetValue(T, ip, comp)`).
  The .cpp names the argument `vdim` and calls `fes->DofsToVDofs(vdim-1, dofs)`
  (1-based, like `GetValue(int i, ip, int vdim = 1)`).
- With the default `comp = 0`, the result is `DofsToVDofs(-1, ...)`. On a
  space with vdim > 1 this gives indices for component -1: negative or wrong
  indices, so wrong values or out-of-range reads. `comp = 1` gives
  component 0.
- Scalar spaces happen to work, because `DofsToVDofs` returns early when
  `vdim == 1` (`fespace.cpp:259`). That is why radaptive does not hit it.
- Fix: be consistent with the sibling `GetValue`/`GetLaplacians`. Either
  `int vdim = 1` for the element-index overload, or 0-based `comp` with
  `DofsToVDofs(comp, dofs)`.

### B2. `GetLaplacian(T, ip, comp)` ignores `T` and resets the mesh's transformation  (confidence: medium)
`fem/gridfunc.hpp:280-282 @a9c6111b9`. The overload calls
`GetLaplacian(T.ElementNo, ...)`, which calls
`fes->GetElementTransformation(i)` and `SetIntPoint` again.
- If `T` is a face or boundary transformation, `ElementNo` is not an element
  number, so the result is wrong or out of range.
- Inside an integration loop this resets the shared mesh transformation. The
  `GetValue(int i, ...)` docs warn exactly against this
  (`gridfunc.hpp:~212`).
- Fix: use `T` directly, as `GetValue(ElementTransformation &T, ...)` does:
  check `T.ElementType == ElementTransformation::ELEMENT` and call
  `fe->CalcPhysLaplacian(T, ...)`.

## Should fix
### S1. Library function without docs, test or CHANGELOG
`gridfunc.hpp:275-284`:
- no Doxygen (rule 0.7);
- extra blank lines, a stray `;` after the inline body, and
  `{return ...;};` not in astyle form;
- not `virtual`, unlike its `GetValue` siblings;
- no unit test (A15), no CHANGELOG entry.
- The existing `GetLaplacians(int i, const IntegrationRule &, ...)`
  (`gridfunc.cpp:596`) already does almost the same, so the new function
  duplicates it.

### S2. The `if`/`else` branches in `GetLaplacian` are identical
`gridfunc.cpp:488-499`. Both branches call `CalcPhysLaplacian`. For non-VALUE
map types the result is wrong. Replace the branches with
`MFEM_VERIFY(fe->GetMapType() == FiniteElement::VALUE, ...)`, as
`GetLaplacians` does with an assert.

### S3. "prevent size error": a resize in a hot library path, root cause unknown  (confidence: medium)
`fem/fe/fe_base.cpp:229 @1714d0d5c` adds `vshape.SetSize(dof, dim)` to
`FiniteElement::CalcPhysDShape`, which every integrator calls.
- The cost is small, but the change hides why the mutable `vshape` had the
  wrong size.
- One known cause: `NURBS_HCurl3DFiniteElement::SetOrder` sets `dof = ...`
  directly instead of `SetDof()` (`fe_nurbs.cpp:1446`), so `vshape` is not
  resized. There may be others.
- Under `MFEM_THREAD_SAFE` the line is redundant.
- Fix: find and fix the element that changes `dof` without `SetDof`. Put the
  failing case in the commit message and add a test.

### S4. The README is a copy of the rbvms README
`radaptive/README.md @130620c15` describes RBVMS lid-driven-cavity and von
Karman runs with `rbvms`/`prbvms`. None of it applies to this app.

### S5. The CMake test is slow and its mesh path is fragile
`radaptive/CMakeLists.txt:21` runs `radaptive` with default options:
- 1100 iterations;
- a VisIt save every iteration;
- the default mesh `../data/square-nurbs.mesh`, which is relative to the run
  directory and probably missing in the build tree.

Also, `add_subdirectory(radaptive)` in the root `CMakeLists.txt` builds the
app in every configuration. Fix: give the test a small iteration option and
an explicit `${PROJECT_SOURCE_DIR}/data` mesh.

### S6. Hard-coded boundary attributes and leaks
`radaptive.cpp:305-313` uses `ess_bdr[1]`, `[3]`, `[0]`, `[2]` without
checking that there are at least 4 boundary attributes. `sfespace`, and `sfec`
in the non-NURBS case, are never deleted (`:284,289`).

## Nits
- N1. The header still has the "MFEM Example 2" banner, sample runs and
  description (`radaptive.cpp:1-38`). Step comments describe ex2 (pull-down
  force, static condensation).
- N2. Wrong doc comments: "Vector coefficient that is constant in space and
  time" on three scalar coefficients (`:107,140,158`).
  `VectorDomainLFDivIntegrator` says "for RT Elements" but computes
  -(f, div v) for vector H1.
- N3. A lot of commented-out code and indentation not formatted with astyle
  (`:66-92`, `:435-525`).
- N4. Magic numbers without explanation: `x *= 100.0`, `pow(T.Weight(), -0.75)`,
  `SwirlExponent(1.0,1000.0,10.0)`.
- N5. The LLNL copyright header in `radaptive/CMakeLists.txt` says "part of
  the MFEM library", but this is a user app.

## Names
| current | suggested | reason |
|---|---|---|
| `GetLaplacian(int i, ip, int vdim)` / `(T, ip, int comp)` | one convention (`vdim` 1-based for index overloads, `comp` 0-based for `T` overloads) | B1 |
| `MeshMotionForcing` | `ResidualMonitorFunction` or `MeshDensity` | it returns h²·\|residual\|, not a force |
| `LambdaCoefficient`/`MuCoefficient` | one `ScaledJacobianCoefficient(c, exponent)` | identical classes |
| `radaptive` | `r-adaptivity` app name is fine; README must say what it is | — |

## Good
- `SwirlExponent` documents its chain-rule derivation. The gradient and
  Laplacian formulas match the code.
- The reference-solution convergence check on refined meshes is a good habit.

## Notes / open questions
- Only the two library commits need a decision about MFEM upstream. I suggest
  moving `GetLaplacian` into the app as a helper until it has a test, and
  replacing the fe_base change with a root-cause fix.
