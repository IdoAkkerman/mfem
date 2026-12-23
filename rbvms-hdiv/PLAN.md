# rbvms-hdiv: RBVMS with a NURBS H(div) velocity (CPU, then libCEED)

There is no PLAN.md for this directory in the main checkout. This plan is the
job description (`library-jobs/rbvms-hdiv.md`) plus the design decisions taken
at the start of the job. Decisions that are not fixed by the job description
are marked **(decision)**; they are repeated in the report under "Open
questions" or "Deviations".

## Goal
A single-phase RBVMS solver for incompressible flow, the method of
`miniapps/fluids/rbvms`, with
- the velocity in `NURBS_HDivFECollection(p)` and the pressure in the
  compatible `NURBSFECollection(p)` (single patch), so that
  div V_h = Q_h and the discrete velocity is exactly divergence free;
- the H(div) machinery (Piola-mapped shapes, strong normal velocity, Nitsche
  tangential velocity, block preconditioner) ported from `rbvms-ls/`'s H(div)
  integrators, without the level set;
- the physics in a pointwise header from the start (overview section 8, G1);
- then the libCEED version, as job G's step 5, with an H(div) NURBS basis for
  libCEED (library commits).

## Weak form (decision: the RBVMS form of miniapps/fluids/rbvms, minus PSPG)
Unknowns: the rates k_u, k_p (BlockTimeDepNonlinearForm), states
u = u0 + dt k_u, p = p0 + dt k_p, as in rbvms.
- Strong residuals: r_m = rho (k_u + grad u u) + grad p - mu (lap u + grad div u) - f,
  r_c = div u. The viscous term needs the physical Hessian of the Piola-mapped
  velocity (CalcPhysVHessian, L5); it is included for all orders (`-hess`,
  default on) because the velocity is at least quadratic in its own direction.
- tau_m = (rho^2 (Ct/dt^2 + u.G u) + Cd^2 mu^2 G:G)^{-1/2}, tau_c = 1/(tau_m tr G),
  Cd = 24, Ct = 1 (rbvms values).
- u' = -tau_m r_m, p' = -tau_c r_c (grad-div), u~ = u + u'.
- Momentum: (w, rho k_u - f) + (grad w, 2 mu eps(u) - rho u~ (x) u~ - (p + p') I).
- Continuity: -(q, div u). **No PSPG**: Galerkin continuity is what makes
  div u_h = 0 exactly; consequently the pressure-pressure block is zero.
- `-form 1` (decision, for cross-checking the port): the SUPG form of
  `rbvms-ls-hdiv` (Galerkin advective convection, SUPG term rho u' (x) u only,
  no viscous Hessian, Cd = 6 via `-cd`). With equal fluid properties it should
  reproduce `rbvms-ls-hdiv` (single fluid) to the Newton tolerance.
- Boundaries: normal velocity strong on all boundaries (H(div) essential dofs,
  keeps its initial value). Tangential velocity weakly (Nitsche, the rbvms
  weak BC: consistency, symmetric dual consistency, penalty Cb mu |J^{-1} n|,
  Cb = 8, inflow convection) on `-wbc` boundaries, free (slip) on `-slip`
  boundaries. Pressure and normal-penalty terms of the rbvms weak BC vanish
  with a strong normal velocity and are left out.
- Quadrature: the rbvms-ls-hdiv rule, order 2p+2 (Gauss, tensor), p the
  pressure order.

## Pointwise physics (G1)
`qf_rbvms_hdiv.h`: residual templated on the scalar type, exact tangent with
forward-mode dual numbers (no second copy of the physics), weak-BC residual and
tangent. Inputs at a point: physical u, grad u, Hess u, k_u, p, grad p, the
metric G, rho, mu, f, dt. Outputs: coefficients of w, grad w and q.
The CPU integrators only evaluate the Piola-mapped shapes (CalcPhysVShape,
CalcPhysDVShape, CalcPhysVHessian), call the pointwise functions, and test.
Unit test: pointwise tangent vs finite differences.

## Order of work and checks
1. PLAN.md (this file).
2. Pointwise header + test of the tangent vs finite differences.
3. CPU integrators, driver `rbvms-hdiv` (parallel), problems: lid-driven cavity,
   manufactured solution. Checks:
   - element Jacobian vs finite differences of the residual (driver option);
   - ||div u_h|| at round-off;
   - `-form 1` vs `rbvms-ls-hdiv` (single fluid) on the LDC;
   - LDC vs rbvms (H1) at the same resolution, differences discussed;
   - manufactured solution, convergence rates on square and curved NURBS meshes
     (polynomial curved and rational).
   - smoke test (`add_test`).
4. Library: libCEED H(div) basis (contravariant Piola map in the QFunction,
   gradient with the derivatives of J, Hessian with the third derivatives),
   unit tests against CalcPhysVShape/CalcPhysDVShape/CalcPhysVHessian.
5. rbvms-hdiv on libCEED (`-d ceed-cpu|ceed-cuda -ceed -pc 0`): Newton
   histories vs the CPU path on /cpu/self and /gpu/cuda, small meshes.

## Solvers (free to choose)
Newton with the exact pointwise tangent; FGMRES with the block preconditioner
of rbvms-ls-hdiv (momentum ILU/AMG, scaled pressure mass Schur complement)
on the CPU; no preconditioner on the libCEED path (`-pc 0`).
