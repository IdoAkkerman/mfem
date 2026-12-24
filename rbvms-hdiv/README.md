# rbvms-hdiv

Single-phase residual-based VMS (RBVMS) solver for incompressible flow,
following `miniapps/fluids/rbvms`. The velocity is in
`NURBS_HDivFECollection(p)` and the pressure in the compatible
`NURBSFECollection(p)` on one patch, so div V_h = Q_h and the discrete
velocity is divergence free up to the solver tolerance. The weak form and
the design decisions are in `PLAN.md`.

## Files
- `qf_rbvms_hdiv.h`: pointwise physics, templated on the scalar type. It holds
  the interior residual and the weak-BC (Nitsche) residual. Tangents come
  from forward-mode dual numbers.
- `integrator.hpp/.cpp`: CPU block integrators (Piola-mapped NURBS shapes,
  CalcPhysVShape / CalcPhysDVShape / CalcPhysVHessian), and the libCEED
  description of the interior integrator (`GetCeedInfo`).
- `qf_rbvms_hdiv_ceed.h`: the libCEED QFunctions. They call the same
  pointwise physics through the H(div) field helpers of
  `fem/ceed/interface/timedep_qf.h`.
- `problems.hpp`: lid-driven cavity (1), manufactured steady solution (2),
  regularized cavity (3, a smooth lid used for diagnostics).
- `mesh_util.hpp`: `-dist` curving of the unit square.
- `rbvms-hdiv.cpp`: the parallel driver.
- `ldc_sample.cpp`: samples the centrelines of a saved solution, for
  comparison with Ghia et al.
- `rbvms_hdiv_test.cpp`: unit tests. They check the pointwise tangents
  (interior and weak BC) and the element Jacobians against finite differences.
- `results/`: scripts and small results of the checks (see below).

## Usage
```
mpirun -np 4 rbvms-hdiv -m ../data/square-nurbs.mesh -r 4 -o 1 -p 1 -wbc 1 \
       -dt 0.1 -tf 20
```
Important options (`-h` lists all of them):
- `-o`: pressure order. The velocity is one order higher in its own direction.
- `-p`: problem. `-wbc`/`-slip` list the boundary attributes where the tangential
  velocity is imposed weakly (Nitsche) or left free. The normal velocity is
  essential on all boundaries.
- `-form 0|1`: 0 is the RBVMS form of `miniapps/fluids/rbvms` without PSPG.
  1 is the SUPG form of `rbvms-ls-hdiv`; with `-no-hess -cd 6 -cb 12` it
  reproduces `rbvms-ls-hdiv` for a single fluid.
- `-hess/-no-hess`: velocity Hessian (viscous term) in the strong residual.
- `-dist`: curve the unit-square mesh (polynomial curved geometry).
- `-fdc eps`: finite-difference check of the Jacobian.
- `-zic`: zero initial condition, except for the essential normal dofs.
- libCEED: `-d ceed-cpu` or `-d ceed-cuda[:/gpu/cuda/ref|shared|gen]`
  `-ceed -pc 0`. The interior integrator is evaluated with libCEED. The
  boundary (Nitsche) integrators stay on the CPU path. `-cc` compares the
  residual and the Jacobian action of the libCEED form against a CPU copy
  before every step. The exit code is 2 if the relative difference is larger
  than 1e-10.

## Limitations
- The libCEED path runs without a preconditioner (`-pc 0`, plain FGMRES).
- 3D on libCEED needs `-no-hess`. With the Hessian, the operator needs 14
  QFunction inputs and 5 outputs. libCEED 1.1.2 overflows its field arrays in
  `CeedOperatorDestroy` when inputs plus outputs exceed 16, so the driver
  stops with a clear error.
- `/gpu/cuda/gen` (libCEED 1.1.2) only runs the smallest H(div) cases
  natively. For 2D pressure order 2 the kernel launch fails
  (CUDA_ERROR_INVALID_VALUE: static shared memory > 48 KB), and larger cases
  fall back to `/gpu/cuda/ref`. Use `/gpu/cuda/ref` or `/gpu/cuda/shared`.
- Constant density and viscosity; single patch.

## Checks (scripts in `results/`)
- `run_mms.sh`, `mms_table.py`, `mms_rates.md`: MMS convergence on the
  square, distorted (curved polynomial) and pipe (rational) meshes for
  pressure orders 1 to 3. All rates are optimal.
- `run_ldc.sh`, `ldc_compare.py`, `ldc/summary.md`: Re 100 cavity against
  Ghia et al., and against `rbvms` (H1) at the same resolution.
- `div_check.txt`: ||div u_h|| at round-off.
- `lsform_check.txt`: `-form 1` against `rbvms-ls-hdiv`.
- `run_ceed_cmp.sh`, `newton_cmp.py`, `ceed-*.summary`: Newton histories of
  the libCEED path against the CPU path on /cpu/self and /gpu/cuda.

## Tests
`ctest -R rbvms.hdiv` runs the unit test, a short cavity run with the
finite-difference Jacobian check, and (with libCEED) a libCEED run with `-cc`.
