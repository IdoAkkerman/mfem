# Review: rbvms-hdiv-ceed
Base: tudship-next @ f96125b0e; own commits: 8 (4135a47ae..ecafc4d9c); size: about 50 files, about +6.1k/-50
(library: 9126757d1 6 files +978/-43, 461249930 2 files +43/-1; the rest is the new app `rbvms-hdiv/`).
Purpose: a new RBVMS app with a NURBS H(div) velocity and the compatible pressure (CPU first,
then libCEED). It adds two library commits: H(div) fields (contravariant Piola map) in
`ceed::TimeDepOperator`, and a fix of `GridFunction::GetVectorValue(int, ...)` on NURBS vector spaces.
Verdict: **ready after small fixes**. The Piola math is correct and the tests against the CPU
are good. Not tested: the 3D Hessian path. `Setup()` is now very long. The app prints a wrong CFL with `-ceed`.
Counts: bug 0, should fix 4, nit 9

## Bugs
None found. I checked the Piola formulas by hand (below, under Good). They agree with
`CalcPhysDVShape_RT`/`CalcPhysVHessian_RT`.

## Should fix
### S1. The 3D Hessian Piola path is not tested by anything  (confidence: high; verified: yes, by reading the tests)
`fem/ceed/interface/timedep_qf.h` @ 9126757d1: `ceedtd_piola()` with `second = 1`
(`ceedtd_sym3`, the `d3[i][10]` packing, `dg_b/dxi_c`) and the Hessian branch of
`ceedtd_eval_hdiv()`. The unit test "CEED time-dependent block form, NURBS H(div)"
(`tests/unit/ceed/test_ceed_timedep.cpp` @ 9126757d1) runs Hessians only in 2D. The 3D
section is "cube-nurbs (3D, no Hessian)". In 3D the third-derivative ordering (10 sorted triples)
and `ceedtd_sym3` are the parts most likely to be wrong, and none of it runs. The apps cannot reach it either:
3D H(div) with a Hessian plus a pressure field needs 19 fields, more than the 16 allowed (the report says this).
Fix: add a 3D test with a single H(div) field and Hessians. That needs 1 geo + 10 inputs + at most
4 outputs = 15 fields, so it fits. Otherwise, say in the `timedep_qf.h` header doc that the 3D Hessian path is not tested.

### S2. `TimeDepOperator::Setup()` is now about 520 lines  (confidence: high)
`fem/ceed/interface/timedep.cpp:257-778` @ 9126757d1. The H(div) case is added as
`if (fhdiv[s]) {...; continue;}` blocks in five places: the group key, the QFunction inputs, the QFunction
outputs, the bases, and the operator fields. It also adds a `piola` block to the geometry loop. The
input/output names (`"z"+s+"t"+t`, `"v"+s+"t"+t`) and their counts are built twice: once for the
QFunction (lines ~440-490) and once for the operator (lines ~722-765). The two copies must stay in step.
Example: the outputs use `t0`/`nt` logic at `timedep.cpp:753-755` that differs from the QFunction side
(`nt = (tv||tg ? 1 : 0) + (tg ? dim : 0)`). Both give the same set, but only after some thought.
Suggest small helpers: one that lists the fields of field s (name, size, eval mode, basis), used by both
the QFunction and the operator; `CreateHdivBases()`; `AppendPiolaGeometry()`. Also give the literal `16`
(`timedep.cpp:491`) a name, e.g. `constexpr int max_ceed_fields = 16; // CEED_FIELD_MAX in libCEED 1.1.2`.

### S3. The `GetVectorValue` fix depends on call order; the sibling overloads use the element instead  (confidence: high)
`fem/gridfunc.cpp:485` @ 461249930. The fix is correct: `VectorDim()` → `GetTypicalFE()` →
`GetFE(0)` reloads the shared NURBS element, so it must run before `GetFE(i)`. But the fix relies on
call order plus a comment. In the same file, `GetVectorValue(ElementTransformation &, ...)`
(~line 990) and `GetVectorFieldValues` (~line 1188) use
`std::max(sdim, fe->GetRangeDim())`, which does not depend on call order. Using the same expression here
would make the code consistent and remove the hidden coupling. It also removes the extra
`GetTypicalFE()` call, which now happens for scalar fields too:
```cpp
   else
   {
      const int sdim = fes->GetMesh()->SpaceDimension();
      const int vdim = std::max(sdim, FElem->GetRangeDim());
```
(Opinion: the root cause is that NURBS `GetFE(i)` returns a shared, mutable element. That is
outside this commit, but it is worth a note in the commit message.)

### S4. rbvms-hdiv prints CFL = 0 (or a stale value) with `-ceed`  (confidence: medium; verified: no)
`rbvms-hdiv/rbvms-hdiv.cpp:705` @ ecafc4d9c prints `interior_int->GetCFL()`. `cfl` is reset in
`RBVMSIntegrator::SetTime()` (`integrator.hpp:85`) and is updated only in the CPU
`AssembleElementVector` (`integrator.cpp` ~line 184). With `-ceed`, the QFunction computes `cfl2`
and then drops it (`qf_rbvms_hdiv_ceed.h`, `hdiv_residual(..., cfl2)`). So the "CFL (rank 0)" line is
not the CFL of the run. Fix: print "n/a" with `-ceed`, or compute the CFL once per step on the
CPU from the converged state.

## Nits
### N1. Library style and docs
- `timedep.cpp`: re-indented lines over 80 columns (e.g. the `CreateBasis(... HAg.data(), ir)`
  lines at 85-93 columns), and some in `timedep_qf.h` (`int piola; ///< ...`, the
  `R[i][b] += ...` line in `ceedtd_write_test_hdiv`).
- `timedep.hpp` class doc: "H(div) fields (e.g. NURBS_HDivFECollection)". Standard `RT_*` spaces
  have signed dofs and stop at `MFEM_VERIFY(dof >= 0, "oriented dofs are not supported")`
  (`timedep.cpp:583`). Say "NURBS H(div) (unsigned dofs) only".
- `hess_geo` is also set when only an H(div) field needs Hessians (`timedep.cpp` ~line 283). The
  scalar Hessian data (`Th`, `lhm`: dim*nh + nh*nh values per point) is then stored but not used, and the
  Piola block stores `d2x` a second time. This only costs memory.
- No CHANGELOG entry for the `GridFunction::GetVectorValue` fix (rule 0.11). Fork-wide habit.
### N2. Tests
- The new `GetVectorValue` test is in `tests/unit/fem/test_calcdvshape.cpp`. It belongs in
  `test_gridfunc.cpp` or a NURBS test file (A15: file per topic).
- `CompareHdivForms` prints with `mfem::out` (test_ceed_timedep.cpp @ 9126757d1). Rule 0.12: use
  `INFO`/`CAPTURE`. The file around it does the same.
### N3. App
- `results/run_*.sh` default to `/hdd/ido/fork/tudship-wt/rbvms-hdiv-ceed-build`. Positional args
  override it, but the defaults are machine-specific.
- `ldc_sample` deliberately does not delete the loaded VisIt collection, because of a double free of the
  NURBS extension in the library (6fc4f7848 message). It is documented. The library bug should get
  its own issue or job.
- The size of the committed results is fine: about 2.2k lines of small text tables, one 64-line mesh, no binaries.

## Names
| current | suggested | reason |
|---|---|---|
| `piola2` (timedep.hpp) | `piola_hess` | says what the 2 means (third derivatives for Hessians) |
| `CeedTDHeader::piola` bit 1 | keep, but document "bit 1 = third derivatives present" in the field name or as a `#define CEEDTD_PIOLA_HESS 2` | it is a magic bitfield |
| `t0`, `nt` (timedep.cpp:753) | drop `t0`, use `n_out_s` | `t0` is 0 whenever there is an output |
| `vec_dim` (gridfunc.cpp:485) | (go away with S3) | |

## Good
- Piola math checked by hand: g_b = J⁻¹_ai ∂_b J_ia = ∂_b ln det J; first and second
  derivatives of s·J·v including dg_b/dξ_c = J⁻¹ d³x − tr(M_c M_b); the physical Hessian with the
  Γ = J⁻¹ d²x correction and the packed C; the test-function transpose
  (coefficient of v_a = s(J_ia rv_i + R_ib(∂_b J_ia − g_b J_ia)), of ∂_b v_a = s J_ia R_ib). All correct.
  Using no NURBS weights for H(div) is right: `NURBS_HDiv2DFiniteElement::CalcVShape` uses no weights.
- The "packed EVAL_GRAD" trick (one input per quantity, with dim reference components as the
  "derivative" index) keeps the field count low and uses only standard libCEED features.
- The CPU reference in the unit test uses the library's `CalcPhysVShape/DVShape/VHessian`, on
  square, curved polynomial, rational and 3D meshes, with an essential boundary.
- The pointwise physics is shared exactly by CPU and libCEED. The metric, rule and force are evaluated
  the same way. `-cc` agrees to 1e-15 on /cpu/self, cuda ref and cuda shared (results/ceed-*.summary).
- f90562b74 is correct and well argued. The conservative-form boundary flux ρ(u·n)ũ, with ũ = u on
  outflow and u_g on inflow, is the Bazilevs–Hughes upwind form. It is consistent, and its tangent
  includes the derivative of u·n. The pipe MMS goes from rates 1.5/0.5 to 3/2 (results/mms-pipe*.txt).

## Notes / open questions
- Form 1 (`qf_rbvms_hdiv.h` ~line 375) keeps the rbvms term ρ(u·n)(u−u_g) on **outflow**
  (u·n ≥ 0). It is consistent, because it vanishes for the exact solution. But the standard
  advective-form weak BC acts on inflow (−ρ min(u·n,0)(u−u_g)). Also, `miniapps/fluids/rbvms/qf_rbvms.h:497`
  calls the same branch "inflow part". This is inherited, but worth a decision (the report already lists it as open).
- `/gpu/cuda/gen` fails for 2D order ≥ 2 (shared memory, launch error that is not caught). This is documented in
  results/ceed-cuda.summary and the README. It is a libCEED limit, not an MFEM bug.
- `RBVMSIntegrator::GetCeedInfo` returns false on ranks with no elements (`integrator.cpp:338`). That
  rank then takes the CPU path with nothing to do. I found no collective in `SetupCeed`, so this is harmless.
