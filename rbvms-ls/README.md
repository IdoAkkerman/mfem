# Residual-based Variational Multi-Scale

This miniapp implements the Residual-based Variational Multi-Scale (RBVMS)
method for incompressible flow.

For more details see:

[1] Y Bazilevs, VM Calo, JA Cottrell, TJR Hughes, A Reali, G.Scovazzi <br>
    [Variational multiscale residual-based turbulence modeling for large eddy simulation of incompressible flows](https://www.sciencedirect.com/science/article/pii/S0045782507003027). <br>
    CMAME Volume 197, Issues 1–4, 1 December 2007, Pages 173-201

[2] Y Bazilevs, I Akkerman <br>
    [Large eddy simulation of turbulent Taylor–Couette flow using isogeometric analysis and the residual-based variational multiscale method](https://www.sciencedirect.com/science/article/pii/S0021999110000239). <br>
    CMAME Volume 229, Issue 9, 1 May 2010, Pages 3402-3414

---
## Lid driven cavity

For a a serial computation on standard linear quadrilatoral finite elements run:

```
 rbvms -m ../../../data/inline-quad.mesh -o 1 -r 4 \
-p 0 -rho 1 -mu 0.001 \
--strong-bdr "1 2 3 4" \
-s 21 -dt 0.01 --dt_vis 0.01 -tf 10 \
-lt 1e-3 -li 250 -ni 10 -ri 10 | tee log-ldc
```

For the same simulation, but in parallel run:

```
mpirun -n 4 \
prbvms -m ../../../data/inline-quad.mesh -o 1 -r 4 \
-p 0 -rho 1 -mu 0.001 \
--strong-bdr "1 2 3 4" \
-s 21 -dt 0.01 --dt_vis 0.01 -tf 10 \
-lt 1e-3 -li 250 -ni 10 -ri 10 | tee log-ldc-par
```

We also support higher continuity NURBS simulations, for quadratic C1 discretisation run:

```
 rbvms -m ../../../data/square-nurbs.mesh -o 2 -r 4 \
-p 0 -rho 1 -mu 0.001 \
--strong-bdr 1 \
-s 21 -dt 0.01 --dt_vis 0.01 -tf 10 \
-lt 1e-3 -li 250 -ni 10 -ri 10 | tee log-ldc-nurbs
```

For the same simulation, but in parallel run:

```
mpirun -n 4 \
prbvms -m ../../../data/square-nurbs.mesh -o 2 -r 4 \
-p 0 -rho 1 -mu 0.001 \
--strong-bdr 1 \
-s 21 -dt 0.01 --dt_vis 0.01 -tf 10 \
-lt 1e-3 -li 250 -ni 10 -ri 10 | tee log-ldc-nurbs-par
```

---
## Von karman vortex street

This is a genuine unsteady benchmark. For the case of standard finite elements, 
on triangles in this case, we first need to generate a mesh.

```
gmsh von-karman-tri.geo -2 -format msh22 -clscale 0.15 
```

Note that `-clscale` controls the size of the elements generated.

For a simulation with weak enforcement of the boundary condition on the circle run:

```
 rbvms -m von-karman-tri.msh -o 1 -r 0 \
-p 1 -rho 1 -mu 0.01 \
--strong-bdr "1 2" --outflow-bdr 4  --weak-bdr 3 \
-s 45 -dt 0.1 --dt_vis 0.5 -tf 100 \
-lt 1e-3 -ni 20 -ri 10 | tee log-vkvs-tri
```

For the same simulation, but in parallel run:

```
mpirun -n 4 \
prbvms -m von-karman-tri.msh -o 1 -r 0 \
-p 1 -rho 1 -mu 0.01 \
--strong-bdr "1 2" --outflow-bdr 4  --weak-bdr 3 \
-s 45 -dt 0.1 --dt_vis 0.5 -tf 100 \
-lt 1e-3 -ni 20 -ri 10 | tee log-vkvs-tri-par
```

We also support higher continuity NURBS simulations, for quadratic C1 discretisation run:

```
 rbvms -m von-karman-nurbs.mesh -r 4 -o 2 \
-p 1 -rho 1 -mu 0.01 \
--strong-bdr "1 2" --outflow-bdr 4  --weak-bdr 3 \
-s 45 -dt 0.1 --dt_vis 0.5 -tf 100 \
-lt 1e-3 -ni 20 -ri 10 | tee log-vkvs-nurbs
```

For the same simulation, but in parallel run:

```
mpirun -n 4 \
prbvms -m von-karman-nurbs.mesh -r 4 -o 2 \
-p 1 -rho 1 -mu 0.01 \
--strong-bdr "1 2" --outflow-bdr 4  --weak-bdr 3 \
-s 45 -dt 0.1 --dt_vis 0.5 -tf 100 \
-lt 1e-3 -ni 20 -ri 10 | tee log-vkvs-nurbs-par
```


---
## Pointwise physics and libCEED: `rbvms-ls`

The physics of the `rbvms-ls` integrators (RBVMS momentum and continuity,
level-set SUPG, the weak normal boundary condition, the smoothed Heaviside)
is written once, as pointwise functions in `qf_rbvms_ls.h`. The CPU
integrators (`integrator.cpp`) and the libCEED QFunctions
(`qf_rbvms_ls_ceed.h`) both call these functions. `rbvms_ls_test` checks the
pointwise tangents against finite differences and the element residuals and
Jacobians against a frozen copy of the original code (`test/`).

Options (the defaults keep the original behaviour):

- `-d <device>`: device, e.g. `ceed-cpu` or `ceed-cuda:/gpu/cuda/gen`.
- `-ceed`: evaluate the interior integrator (residual and matrix-free
  Jacobian action) with libCEED. Needs a ceed device, `-jac 1` or `-jac 2`
  and `-pc 0`. The weak boundary condition and the redistancing
  (`dist_solver`) stay on the CPU.
- `-jac 0|1|2`: 0 the original approximate Jacobian, with the force of the
  last residual evaluation; 1 the same with the force evaluated at each
  point; 2 the exact Jacobian.
- `-pc 1|0`: block ILU preconditioner (default) or none.
- `-kd <n>`: FGMRES restart length (default 50). Without a preconditioner the
  restarted FGMRES stalls on the continuity equation; use `-kd 1000` on small
  meshes.

`rbvms_ls_ceed_test -d ceed-cpu` (or a CUDA device) compares the libCEED
residual and Jacobian action with the CPU form. A short dambreak with the
libCEED path, on the CPU or on the GPU:
```
rbvms-ls -m ../../data/square-nurbs.mesh -r 2 -o 1 -l dambreak.so \
--normal-bdr 1 -s 45 -dt 0.01 -tf 0.03 -nsk0 1 -nsk1 0 -lt 1e-6 \
-li 1000 -kd 1000 -jac 1 -pc 0 -d ceed-cuda:/gpu/cuda/gen -ceed
```

---
## H(div) velocity on NURBS meshes: `rbvms-ls-hdiv`

`rbvms-ls-hdiv` is a version of `rbvms-ls` with the velocity in an H(div)
NURBS space and the pressure in the compatible NURBS space (as in
`miniapps/nurbs/nurbs_stokes.cpp`), so that div(V_h) = Q_h and the discrete
velocity is divergence free up to the solver tolerances. The continuity
equation has no PSPG terms.

This solver and the two versions of it below (`rbvms-ls-hdiv-split` and
`rbvms-ls-hdiv-sharp`) run in parallel. Parallel NURBS H(div) spaces come from
[mfem#5098](https://github.com/mfem/mfem/pull/5098). As long as the solvers
converge, the results do not depend on the number of ranks, up to the solver
tolerances. The iteration counts do, because the preconditioners depend on the
partition.

Limitations:

- Single-patch NURBS meshes only (`NURBSExtension::GetDivExtension`).
- The velocity gradient uses `CalcPhysDVShape`, exact for affine elements.
- The normal velocity is imposed strongly on all boundaries and keeps its
  initial value. The tangential velocity is free (`--slip-bdr`) or imposed
  weakly with Nitsche (`--weak-bdr`).
- No restart files.

The Jacobian is solved with FGMRES and a block lower triangular
preconditioner. The Schur complement is approximated by a scaled pressure
mass matrix M_p(c), chosen with `--schur-scaling`: `0` for c = dt/mu (Stokes)
and `1` (default) for c = dt/(mu + rho h^2/dt). The factor dt appears because
the unknowns are time derivatives.

The fluid properties are set with `-rho0 -rho1 -mu0 -mu1` (default air and
water; the level set is positive in fluid 1). Each step writes to
`output_000000.dat` the level set volume after the flow update, after
redistancing and after the volume correction, the size of the correction,
the L2 norm of div u and the Newton and FGMRES iteration counts. Use
`--no-volume-correction` to see the drift without correction; `rbvms-ls` has
the same switch and output.

Compile the case library first, e.g. `gcc -shared -fPIC -o ldc.so ldc.c`.

Lid driven cavity, single fluid, Re = 100:
```
mpirun -np 4 rbvms-ls-hdiv -m ../../data/square-nurbs.mesh -r 4 -o 1 \
-l ldc.so --weak-bdr 1 -rho0 1 -rho1 1 -mu0 0.01 -mu1 0.01 \
-dt 0.05 -tf 2 -dtv 1
```

Dambreak (slip walls). The consistent discontinuity capturing (`-nsk1`) is
off by default in `rbvms-ls-hdiv`: for a fluid at rest its viscosity is huge
and Newton stalls. Without any discontinuity capturing the run diverges when
the water hits the wall (t = 0.34 on this mesh); the inconsistent one
(`-nsk0 1`) keeps it stable:
```
mpirun -np 4 rbvms-ls-hdiv -m ../../data/square-nurbs.mesh -r 4 -o 1 \
-l dambreak.so --slip-bdr 1 -s 45 -dt 0.01 -tf 0.5 -dtv 0.1 -nsk0 1
```
and for comparison `rbvms-ls` on the same mesh, with the same options:
```
mpirun -np 4 rbvms-ls -m ../../data/square-nurbs.mesh -r 4 -o 1 \
-l dambreak.so --normal-bdr 1 -s 45 -dt 0.01 -tf 0.5 -dtv 0.1 \
-nsk0 1 -nsk1 0 -lt 1e-6
```

Manufactured Stokes solution (`mms.c`, as problem 3 of `nurbs_stokes`):
```
mpirun -np 4 rbvms-ls-hdiv -m ../../data/square-nurbs.mesh -r 4 -o 1 \
-l mms.so --weak-bdr 1 -rho0 1e-3 -rho1 1e-3 -mu0 1 -mu1 1 \
-dt 1 -tf 4 -dtv 100
```

### Pointwise physics and libCEED (H(div) solvers)

The physics of `rbvms-ls-hdiv`, `rbvms-ls-hdiv-split` and
`rbvms-ls-hdiv-sharp` (RBVMS momentum with SUPG and grad-div, Galerkin
continuity, level-set SUPG, the Nitsche tangential condition, the fluid
properties) is written once, as pointwise functions in `qf_rbvms_ls_hdiv.h`.
The CPU integrators (`integrator_hdiv.cpp`, `integrator_hdiv_sharp.cpp`) and
the libCEED QFunctions (`qf_rbvms_ls_hdiv_ceed.h`) both call these functions.
`rbvms_ls_hdiv_test` checks the pointwise tangents against finite differences
and the element residuals and Jacobians against a frozen copy of the original
code (`test/ref_integrator_hdiv*`).

Options of `rbvms-ls-hdiv` (the defaults keep the original behaviour):

- `-d <device>`: device, e.g. `ceed-cpu` or `ceed-cuda:/gpu/cuda/ref`.
- `-ceed`: evaluate the interior integrator (residual and matrix-free
  Jacobian action) with libCEED. Needs a ceed device and `-pc 0`. The weak
  boundary condition, the redistancing and volume correction (`dist_solver`)
  stay on the CPU. 2D only: in 3D the operator needs 17 QFunction fields,
  above the 16 of libCEED 1.1.2 (the run stops with a clear message).
- `-cc`: with `-ceed`, compare the libCEED residual and Jacobian action with
  a CPU copy of the form before every step (exit code 2 above 1e-10).
- `-jac 0|1`: legacy (original) or exact tangent; also in `-split` and
  `-sharp`.
- `-pc 1|0`: block lower triangular preconditioner (default) or none.
- `-kd <n>`: FGMRES restart length (default 50).

`rbvms_ls_hdiv_ceed_test -d ceed-cpu` (or a CUDA device) compares the libCEED
residual and Jacobian action with the CPU form. A short dambreak with the
libCEED path:
```
rbvms-ls-hdiv -m ../../data/square-nurbs.mesh -r 2 -o 1 -l dambreak.so \
--slip-bdr 1 -s 45 -dt 0.01 -tf 0.03 -nsk0 1 -pc 0 -lt 1e-8 -li 3000 \
-kd 3000 -d ceed-cuda:/gpu/cuda/ref -ceed -cc
```
The split and sharp solvers have no libCEED option: the sharp solver uses
element-dependent cut rules (not one rule per element group), and the split
level set (an element-based space on a NURBS mesh) has not been tried with
the libCEED operator.

---
## Split linear level set: `rbvms-ls-hdiv-split`

`rbvms-ls-hdiv-split` is `rbvms-ls-hdiv` with the level set in a split
linear space instead of a NURBS space: each element is split into simplices
(4 triangles in 2D, 24 tets in 3D) and the level set is linear on each. The
space is `H1Split` (vertex dofs plus the element centers, and in 3D the face
centers) by default, or `H1SplitReduced` (vertex dofs only) with
`--reduced`. It is element based on the NURBS mesh and shares the elements
and reference coordinates with the NURBS velocity and pressure. The residual
and Jacobian integrals, and the redistancing and volume integrals, use
`IntRules.GetSplitRule()`, which is exact for functions that are polynomial
on each simplex. Its order is raised so that the velocity mass terms are
integrated as exactly as with the standard rule. In 2D with `-o 1` this is
48 points per element instead of 9, and a time step costs about 5 times as
much as with `rbvms-ls-hdiv`; in 3D the ratio is larger.

Everything else is as in `rbvms-ls-hdiv`: the density and viscosity use the
smoothed Heaviside of the level set, and the level set is redistanced and its
volume corrected after each step. The options and the output file are the
same, plus `--reduced`. The split level set is the first step towards a sharp interface with
exact cut integration rules (`LinearCutIntRules`).

VisIt reads the velocity and pressure from the collection `step`, but not the
level set: its built-in MFEM does not know the split spaces. The level set is
therefore also written to a second collection, `step_split` in the same
directory, as a standard linear field on the mesh of the simplices of the
split. The values are the same on each simplex, up to the output precision;
only the geometry is approximated on curved meshes, because the simplices are
straight-sided. Open `step_split_*.mfem_root` in VisIt to plot `phi`, and
`step_0*.mfem_root` (without the `step_split` files) to plot `u` and `p`.

Dambreak, with the same options as `rbvms-ls-hdiv` above:
```
mpirun -np 4 rbvms-ls-hdiv-split -m ../../data/square-nurbs.mesh -r 4 -o 1 \
-l dambreak.so --slip-bdr 1 -s 45 -dt 0.01 -tf 0.5 -dtv 0.1 -nsk0 1
```
Lid driven cavity, single fluid, Re = 100:
```
mpirun -np 4 rbvms-ls-hdiv-split -m ../../data/square-nurbs.mesh -r 4 -o 1 \
-l ldc.so --weak-bdr 1 -rho0 1 -rho1 1 -mu0 0.01 -mu1 0.01 \
-dt 0.05 -tf 2 -dtv 1
```

---
## Sharp interface: `rbvms-ls-hdiv-sharp`

`rbvms-ls-hdiv-sharp` is `rbvms-ls-hdiv-split` without a smoothed interface.
The density and viscosity follow the sign of the level set at each quadrature
point. Elements cut by the interface use `LinearCutIntRules`, which have no
points on the interface and follow the jump of the properties.
All other elements use the standard rule, and the level set equation uses
`IntRules.GetSplitRule()`. All dofs stay active in both fluids.

- The level set is not redistanced. Its volume is computed from the cut rules,
  exactly for affine elements. After each step a constant shift of the level
  set restores the initial volume; `--no-volume-correction` switches this off.
- The derivative of the momentum residual with respect to the level set is an
  integral over the interface of the jump of the residual, divided by the norm
  of the level set gradient. `--no-interface-jacobian` leaves it out of the
  Jacobian (inexact Newton).
- The cut rules are reused while the level set does not change, e.g. for the
  residual and the Jacobian of one Newton iteration; `--no-cut-cache` switches
  this off.

Each step writes to `output_000000.dat` the volume after the flow update and
after the correction, the shift, the L2 norm of div u, the Newton and FGMRES
iteration counts, the number of element cut rules built and the time spent on
them (both since the start, without boundary faces), and the time of the solve
of this step. The number of rules is the sum over all ranks; the times are
those of the slowest rank.

As for `rbvms-ls-hdiv-split`, VisIt cannot read the split level set in the
collection `step`; plot `phi` from the second collection, `step_split`.

The dambreak needs a smaller time step than `rbvms-ls-hdiv`. With `-dt 0.01`
Newton diverges when the water hits the wall (t = 0.33 on this mesh). With
`-dt 0.005` the run gets past the impact, although a few steps reach the Newton
iteration limit; with `--reduced` it still diverges there.

Dambreak:
```
mpirun -np 4 rbvms-ls-hdiv-sharp -m ../../data/square-nurbs.mesh -r 4 -o 1 \
-l dambreak.so --slip-bdr 1 -s 45 -dt 0.005 -tf 0.4 -dtv 0.1 -nsk0 1
```
