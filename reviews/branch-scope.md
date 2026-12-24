# Branch scope (generated 2026-12-24, heads as of this run)

## ceed-timedep-rbvms  (head ff9498ece)
```
ff9498ece 2026-12-22 rbvms makefile: the libCEED sample run has no -no-vis option
02f1e4ded 2026-12-22 CEED time-dependent tests: skip 3D order >= 2 on the gen backends
43bea9e9e 2026-12-22 ParBlockTimeDepNonlinearForm: synchronize block aliases (device runs)
711be83a3 2026-12-22 Host/device consistency for the libCEED time-dependent path and rbvms
fbdfd1c6a 2026-12-22 rbvms: optional libCEED evaluation of the interior integrator
518429bfe 2026-12-22 libCEED path for TimeDepNonlinearForm; parallel libCEED tests
0321ec700 2026-12-22 libCEED path for the residual and Jacobian of BlockTimeDepNonlinearForm
0a1e3aade 2026-12-22 rbvms: move the physics into pointwise functions (qf_rbvms.h)
b0e2b6aeb 2026-12-22 Merge add-time-dep-nlform (5a98a8483a, L0 time-dependent form fixes)
   parents: edf39a4fa 5a98a8483
```
## evolution-consistent-start  (head ceb288bdf)
```
ceb288bdf 2026-12-18 Check the error message in the consistent start negative test
c9fcf8835 2026-12-18 Fix comment on the GetGradient issue in the consistent start test
1195f2599 2026-12-18 Add -cs/--consistent-start to ex50, ex50p, ex51, ex51p
7cfb3460f 2026-12-18 Add unit tests for Evolution consistent start [ConsistentStart]
46c1b6f67 2026-12-18 Add Evolution/BlockEvolution::SetConsistentStart
```
## mfem/linear-cut-intrules-dev  (head 21856bec5)
```
21856bec5 2026-12-14 Address review of LinearCutIntRules
1e48a5845 2026-12-14 Add missing standard includes to the LinearCutIntRules tests
0669d91ae 2026-12-14 Add unit tests for LinearCutIntRules
a28dd333c 2026-12-14 Add LinearCutIntRules: exact cut rules on simplices
239949fd6 2026-12-14 Add a Region switch to CutIntegrationRules
```
## mfem/rbvms-ls-hdiv-dev  (head 1a914816b)
```
1a914816b 2026-12-17 Merge branch 'tudship' into rbvms-ls-hdiv-dev
   parents: 855321371 d3bb76f60
855321371 2026-12-14 rbvms-ls-hdiv: fix level set Jacobian, review fixes
7f6d46a71 2026-12-14 rbvms-ls: README, stable dambreak options for rbvms-ls-hdiv
954ba19f2 2026-12-14 rbvms-ls: README section and manufactured solution case for rbvms-ls-hdiv
15faac32c 2026-12-14 rbvms-ls: measure volume drift and div u, switch off volume correction
f9f4ee08e 2026-12-14 rbvms-ls: add rbvms-ls-hdiv driver and lid driven cavity case
a539caa5b 2026-12-14 rbvms-ls: H(div) RBVMS integrators and preconditioner
```
## mfem/rbvms-ls-hdiv-par-dev  (head d36223045)
```
d36223045 2026-12-17 rbvms-ls: wrap comments and clarify the rank dependence in the README
6d7f193ea 2026-12-17 rbvms-ls: document the parallel H(div) drivers
b61012f47 2026-12-17 rbvms-ls: remove the unused serial constructor of SplitVisItOutput
16d95d3fd 2026-12-17 rbvms-ls: run the H(div) drivers in parallel
```
## mfem/rbvms-ls-hdiv-sharp-dev  (head 5f60ee1a5)
```
5f60ee1a5 2026-12-17 Merge branch 'rbvms-ls-hdiv-split-dev' into rbvms-ls-hdiv-sharp-dev
   parents: 683677711 769bdd824
683677711 2026-12-15 rbvms-ls: README, time step of the rbvms-ls-hdiv-sharp dambreak
35ed58767 2026-12-15 rbvms-ls: address review of rbvms-ls-hdiv-sharp
2b6612547 2026-12-15 rbvms-ls: add rbvms-ls-hdiv-sharp with a sharp interface
6b5c6bdff 2026-12-15 rbvms-ls: split the H(div) integrators into reusable parts
```
## mfem/rbvms-ls-hdiv-split-dev  (head 769bdd824)
```
769bdd824 2026-12-17 Merge branch 'rbvms-ls-hdiv-dev' into rbvms-ls-hdiv-split-dev
   parents: 1d6d4c1fd 1a914816b
1d6d4c1fd 2026-12-15 rbvms-ls: README, cost of the split rules in rbvms-ls-hdiv-split
74fdfb3b7 2026-12-15 rbvms-ls: raise the split rule order to match the standard rule
a678337cc 2026-12-15 rbvms-ls: README section for rbvms-ls-hdiv-split
594dee578 2026-12-15 rbvms-ls: add rbvms-ls-hdiv-split driver with a split level set
05f4da6af 2026-12-15 rbvms-ls: optional split integration rules in H(div) integrators and dist_solver
c53ab86d3 2026-12-15 Merge branch 'split-cut-intrules-dev' into rbvms-ls-hdiv-split-dev
   parents: 855321371 b6ae78162
```
## mfem/rbvms-ls-split-output-dev  (head a0538bedb)
```
a0538bedb 2026-12-17 Merge branch 'rbvms-ls-hdiv-sharp-dev' into rbvms-ls-split-output-dev
   parents: 33d1c2058 5f60ee1a5
33d1c2058 2026-12-16 rbvms-ls: address review of the split output
e09499e44 2026-12-16 rbvms-ls: README, describe the step_split collection
cf1cee327 2026-12-16 rbvms-ls: write the split level set for VisIt in both split drivers
6cfbec0d3 2026-12-16 rbvms-ls: add VisIt output of split fields on a simplex mesh
```
## mfem/split-cut-intrules-dev  (head b6ae78162)
```
b6ae78162 2026-12-15 lsf_split_integral: fail if not conservative, CHANGELOG entry
ab4d9eef2 2026-12-15 Add tests for uncut, curved and face-cut split elements
d4574e3e4 2026-12-15 Split cut rules: address review comments
f74de86d5 2026-12-15 Split cut rules: wrap long lines
0b4492d4f 2026-12-15 Add CHANGELOG entry for LinearCutIntRules on split elements
b45da3b98 2026-12-15 Add the lsf_split_integral miniapp
01ad6f706 2026-12-15 Add unit tests for LinearCutIntRules on split elements
81e209799 2026-12-15 Extend LinearCutIntRules to segments, squares and cubes
0f42cdb1f 2026-12-15 Merge branch 'linear-cut-intrules-dev' into split-cut-intrules-dev
   parents: ab1491aa1 21856bec5
```
## mfem/split-elements-dev  (head ab1491aa1)
```
ab1491aa1 2026-12-15 Split elements: address review comments
bff6a3420 2026-12-15 Document the split linear elements in CHANGELOG and GetSplitRule
458714d26 2026-12-15 Add unit tests for the split linear elements and collections
002236247 2026-12-15 Add H1Split_FECollection and H1SplitReduced_FECollection
bf907054b 2026-12-15 Add split linear finite elements on segments, quads and hexes
```
## mfem/split-intrules-dev  (head bf03cfbb7)
```
bf03cfbb7 2026-12-14 GetSplitRule: address review comments
7cd7cbefd 2026-12-14 Add CHANGELOG entry for IntegrationRules::GetSplitRule
baa940a68 2026-12-14 Add unit tests for IntegrationRules::GetSplitRule
fefe22942 2026-12-14 Add IntegrationRules::GetSplitRule
```
## mfem/surface-weight-accuracy-dev  (head 4958999f8)
```
4958999f8 2026-12-14 Compute the weight and left inverse of 3x2 Jacobians from a cross product
```
## nurbs-hdiv-hessian  (head 1a22511df)
```
1a22511df 2026-12-21 Add physical vector Hessians CalcPhysVHessian for NURBS H(div)
f3745fca3 2026-12-21 Add reference vector Hessians CalcVHessian for NURBS H(div)
0848d261b 2026-12-21 Add third derivatives of the element transformation
8e5e96d9c 2026-12-21 Fix NURBS H(div) CalcPhysDVShape on curved geometry
d6ed05fe1 2026-12-21 Clean up FiniteElement::CalcPhysHessian/CalcPhysLaplacian
18ce6f02c 2026-12-21 Add FD tests for physical shape derivatives ([PhysHessian])
```
## nurbs-patch-elem  (head c30dfc34c)
```
c30dfc34c 2026-12-18 Merge remote-tracking branch 'origin/alpha' into tudship
   parents: d3bb76f60 3f25b4fcb
```
## nurbs-patch-pa-fixes  (head 274a276ff)
```
274a276ff 2026-12-22 Fix patch-wise DiffusionIntegrator on curved and multi-patch NURBS meshes
```
## nurbs-periodic-smooth  (head 32f39b661)
```
32f39b661 2026-12-21 nurbs.hpp: merge the ConnectBoundaries doc comments
186383774 2026-12-21 Add NURBSExtension::KnotInsertionTransfer (periodic field transfer)
a9ce2110e 2026-12-21 test_nurbs: fix indentation of [NURBSPeriodic] tests
877ab1f6d 2026-12-21 nurbs_ex1, nurbs_ex1p: add -psm/--periodic-smooth
d77094f9c 2026-12-21 Add C^{p-1} periodic NURBS spaces (opt-in)
```
## nurbs-proj-submesh  (head 3188eefb0)
```
3188eefb0 2026-12-22 NURBSSubMesh: check whole patches before checking for an empty selection
ce0f8ee84 2026-12-22 Add NURBS boundary projection miniapps nurbs_bdr_proj(p)
31c273b8e 2026-12-22 Add NURBSSubMesh and ParNURBSSubMesh: NURBS submeshes of whole patches
cb7121667 2026-12-22 NURBSGridTransfer in parallel; linear output in nurbs_ex1p
67b27a013 2026-12-22 Fix build of nurbs_ex1: use Mesh::NURBSExt()
d766d72c2 2026-12-22 Add NURBSGridTransfer: high-order NURBS to linear NURBS transfer
0fa1c09c0 2026-12-22 Add NURBS point sets, patch evaluation and linear NURBS meshes
165c5b60d 2026-12-22 Add DOF-compatible partitioning of a linear NURBS mesh
```
## nurbs-quadrature  (head 0c8161211)
```
0c8161211 2026-12-22 NURBSPatchRule1D: aim for exactness on T when there are enough unknowns
d56079a0b 2026-12-22 NURBSPatchRule1D: keep exactness on S when fitting the extra space T
1aaa7f18a 2026-12-22 NURBSPatchRule1D: construct from a target spline space
0cfaeb5b7 2026-12-22 NURBSPatchRule1D: active-set fallback for points at element boundaries, Error()
51a1c3ad2 2026-12-22 Add NURBS patch quadrature rules with a fixed number of points per element
```
## nurbs-redesign  (head 279f63d5d)
```
279f63d5d 2026-12-23 NURBS redesign milestone 7: NURBS SubMesh and Lagrange multipliers
56fbe79d7 2026-12-23 NURBS redesign milestone 6: parallel boxes
4ecb18895 2026-12-23 NURBS redesign milestone 5: H(curl), H(div) and L2 on the new core
76ad2fab4 2026-12-23 NURBS redesign milestone 4 (parallel): ex1p with whole patches per rank
0b0578421 2026-12-23 NURBS redesign milestone 4 (serial): H1 spaces on the new core
1f292e121 2026-12-23 NURBS redesign milestone 3: patch topology, knot classes, patches, reader
971bc1f1e 2026-12-23 NURBS redesign milestone 2: 1D transfer operators
8cb0e16a2 2026-12-22 NURBS redesign milestone 1: foundations of the new core
2c145634b 2026-12-22 NURBS redesign: implementation plan (milestone 0)
8cf9adea1 2026-12-22 Add the NURBS redesign spec (snapshot of the design notes)
```
## ode-adaptive-genalpha  (head 26e3de95d)
```
26e3de95d 2026-12-21 Add -adt/--adaptive-dt option to ex50 and ex51
5a9e6fc2f 2026-12-21 Add [ODEAdaptive] unit tests for AdaptiveGeneralizedAlphaSolver
a3b6fcfc1 2026-12-21 Add AdaptiveGeneralizedAlphaSolver (adaptive dt with backward-Euler estimate)
```
## radaptive  (head 1714d0d5c)
```
1714d0d5c 2026-12-17 prevent size error
130620c15 2026-12-17 Add radaptive run app
a9c6111b9 2026-12-17 Get Laplacian of a GF
```
## rbvms-hdiv-ceed  (head ecafc4d9c)
```
ecafc4d9c 2026-12-24 rbvms-hdiv: README, check scripts and results
c5b11e2a3 2026-12-24 rbvms-hdiv: diagnostic options (zero initial condition, regularized cavity, horizontal line sampling)
461249930 2026-12-24 library: GridFunction::GetVectorValue(int, ...) on NURBS vector spaces
f90562b74 2026-12-24 rbvms-hdiv: consistent convective flux in the weak boundary condition
6fc4f7848 2026-12-24 rbvms-hdiv: libCEED evaluation of the interior integrator
9126757d1 2026-12-24 library: NURBS H(div) fields in the libCEED time-dependent operator
5f4141b13 2026-12-23 rbvms-hdiv: RBVMS with a NURBS H(div) velocity on the CPU
4135a47ae 2026-12-23 rbvms-hdiv: plan of the H(div) RBVMS application
```
## rbvms-ls-ceed  (head 5aeff5d40)
```
5aeff5d40 2026-12-24 rbvms-ls: libCEED sample run, initial-state check, README and results
ec51b0a78 2026-12-24 rbvms-ls: device, libCEED, Jacobian, preconditioner and Krylov options
079968973 2026-12-24 rbvms-ls: libCEED path of the interior integrator
5f2ad07f1 2026-12-24 rbvms-ls: move the physics into pointwise functions (qf_rbvms_ls.h) (G1)
```
## rbvms-ls-hdiv-ceed  (head 1d2414876)
```
1d2414876 2026-12-24 rbvms-ls-hdiv: results of the G1 identity and libCEED checks
a6e911ae2 2026-12-24 rbvms-ls-hdiv: README section on the pointwise physics and the libCEED path
b155e3c6c 2026-12-24 rbvms-ls-hdiv: libCEED test and smoke tests
a483742f7 2026-12-24 rbvms-ls-hdiv: device, libCEED, Jacobian, preconditioner and Krylov options
eee466f3c 2026-12-24 rbvms-ls-hdiv: move the physics into pointwise functions (qf_rbvms_ls_hdiv.h) (G1)
6d0e24407 2026-12-24 Merge rbvms-ls-ceed (level-set libCEED coupling) into rbvms-ls-hdiv-ceed
   parents: ecafc4d9c 5aeff5d40
```
## repro-cahnHilliard  (head c792a13a3)
```
c792a13a3 2026-12-23 cahnHilliard: CH4 final states (as Fig. 22)
541a9746e 2026-12-23 cahnHilliard: ch_post.py --ncol and per-area integrals; CH5, CH8 results
963c55088 2026-12-23 cahnHilliard: guard the preconditioner against overflow
b800e6e7e 2026-12-23 cahnHilliard: results for CH2, CH3 seed study and CH6/CH7 (32^3)
58417e6be 2026-12-23 cahnHilliard: ch_post.py snaps shows mid-plane slices for 3D knot files
019ca8b91 2026-12-23 cahnHilliard: run scripts stop at t = 1e3 by default
731c48d75 2026-12-23 cahnHilliard: reject adaptive attempts with a non-converged Newton solve
12515a9a9 2026-12-23 cahnHilliard: ch_post.py topology from both phases (diagonal strips)
37ee8bd85 2026-12-23 cahnHilliard: stop diverging Newton solves before they overflow
3ca7d6332 2026-12-23 cahnHilliard: floor the adaptive error estimate at round-off
38ec19974 2026-12-23 cahnHilliard: cutlines through the disc centre, Remark 8 runs, no duplicate CH4/5 run
92b4bd43f 2026-12-23 cahnHilliard: stop file, flag accepted steps with a failed Newton solve
6ce6a11af 2026-12-23 cahnHilliard: cache the shape data per element, step/monitor timers
46f4c18cb 2026-12-23 cahnHilliard: run scripts per case, post-processing, run diagnostics
e205b120f 2026-12-23 cahnHilliard: pointwise physics, integrator, monitor and driver
ded318bde 2026-12-23 cahnHilliard: add the reproduction plan (PLAN.md)
```
## repro-cahnHilliard-ceed  (head a6b951197)
```
a6b951197 2026-12-24 cahnHilliard: CPU vs libCEED comparison scripts and results
60f8f5983 2026-12-24 cahnHilliard: qf_cahn_hilliard.h compiles in the libCEED CUDA JIT
cba8059fb 2026-12-24 cahnHilliard: optional libCEED evaluation of the integrator
08ac2eaf3 2026-12-24 library: libCEED time-dependent forms: test functions with Hessians
```
## repro-kdvns  (head 22c0be97d)
```
22c0be97d 2026-12-23 kdvns: K3, K4 at 32^3 (statistics); no shape cache for large 3D runs
0d749f878 2026-12-23 kdvns: K0 results (fixed vs scaled parameters, cutlines)
518088b57 2026-12-23 kdvns: K1 and K2 results at 256^2 (statistics, snapshots)
1a631c251 2026-12-23 kdvns: block Gauss-Seidel AMG preconditioners (default: upper GS), run scripts
a5f357520 2026-12-23 kdvns: pointwise NSK physics, integrator, monitor, driver, tests
0adf9c494 2026-12-23 kdvns: add the reproduction plan (PLAN.md)
```
## repro-kdvns-ceed  (head 823c6fd65)
```
823c6fd65 2026-12-24 kdvns: device sync of the initial condition; libCEED comparison results
a785b35d7 2026-12-24 kdvns: host reads for device runs; ceed_cmp.py: knot values, scaled Newton diffs
dccfb8ed2 2026-12-24 kdvns: optional libCEED evaluation of the integrator
1d2182aab 2026-12-24 kdvns: qf_kdvns.h compiles in the libCEED CUDA JIT
5f6d4b870 2026-12-24 library: libCEED time-dependent forms: fields with up to 4 components
2559acb96 2026-12-24 library: libCEED time-dependent forms: test functions with Hessians
```
## repro-shakib  (head 4cd073048)
```
4cd073048 2026-12-23 shakib: H1 in both constrained-node treatments, H5/H2 U reruns
688d86eab 2026-12-23 shakib: keep the raw free equations at constrained nodes (-crows 1), H4 results
462314831 2026-12-23 shakib: H5/S7 corner and S5 flat plate results (h = 0.05 ... 0.0125), H4 script
888fb965b 2026-12-23 shakib: compression corner S7/H5 (rebuilt 104x39 graded mesh), run scripts
346774ae3 2026-12-23 shakib: H1 Poiseuille (Q7 reconstruction), all four variable sets
2a6c05471 2026-12-23 shakib: -check option and S2 smoke test (add_test)
e4038bf03 2026-12-23 shakib: residual-growth guard in steady pseudo-time, C_tau ramp for S5
cf335dc97 2026-12-23 shakib: flat plate case, consistent wall fluxes, S6a script, constraint step halving
8525afcf9 2026-12-23 shakib: H2, H3 runs in all four variable sets
e085e547b 2026-12-23 shakib: S1 model problem, safe Newton with C_tau retry, S2-S4 runs
bed180611 2026-12-23 shakib: driver with case definitions S2, S3, S4, S6, H2, H3
c3f316645 2026-12-23 shakib: pointwise physics (qf_shakib.h), integrators and unit tests
518d63a54 2026-12-23 shakib: add reproduction plan
```
## repro-shakib-ceed  (head d9550061c)
```
d9550061c 2026-12-24 shakib: libCEED results: H3 paper mode without DC on /gpu/cuda/gen
d0e20bc56 2026-12-24 shakib: libCEED comparison scripts and results, largest-difference diagnostic in -check-ceed
5ecddf241 2026-12-24 library: [CeedTimeDep] L-vector maps test: read the plain residual on the host after a device apply
00119ad91 2026-12-24 shakib: optional libCEED evaluation of the volume integrator
0ad42fd25 2026-12-24 library: libCEED time-dependent forms: optional stored linearization (qdata)
8ce50f8fa 2026-12-24 library: libCEED time-dependent forms: optional L-vector maps around the QFunctions
```
## repro-vapor  (head 24c28876c)
```
24c28876c 2026-12-23 vapor: B3 and B4 reduced-run results; B4 interface tracking on x = 0.5
a5befff98 2026-12-23 vapor: B2 Table 2 results; B4 reduced run script and centroid post-processing
c73059519 2026-12-23 vapor: B3 reduced run uses dt 0.02 and GMRES tol 1e-4; B2 entropy and profile plots
af47b1d25 2026-12-23 vapor: FGMRES, ILU(1) default, IC width follows -We, wall tests
4d44001d0 2026-12-23 vapor: faster element Jacobian, ILU(0) default, -load option
4fc415ea0 2026-12-23 vapor: B1 run script and Table 1 results; B2 run script; timers
0f96eada1 2026-12-23 vapor: pointwise physics, integrator, monitor and driver
3b594b47f 2026-12-23 vapor: add the reproduction plan (PLAN.md)
```
## repro-vapor-ceed  (head 0b7fb0a23)
```
0b7fb0a23 2026-12-24 vapor: libCEED vs CPU results (operator checks, FD Jacobian, time stepping on /cpu/self and /gpu/cuda)
3fcd105c9 2026-12-24 vapor: host/device consistency of the driver (CUDA devices)
b0df7ba22 2026-12-24 vapor: CPU vs libCEED comparison scripts (ceed_cmp.sh, ceed_cmp.py)
292393926 2026-12-24 vapor: optional libCEED evaluation of the integrator
52c8dfe90 2026-12-24 library: libCEED time-dependent forms: keep operators with > 16 fields
```
## small-fixes  (head db526a71e)
```
db526a71e 2026-12-23 Use the consistent start in the adaptive generalized-alpha Evolution test
39ce68d37 2026-12-23 rbvms-ls: fix the restart of the generalized-alpha rate
eb567a9ee 2026-12-23 Include the Piola-map derivatives in NURBS H(curl) CalcPhysDVShape
3d9452347 2026-12-23 Use Mesh::NURBSExt() accessor in nurbs_ex24p and register its sample runs
```
## timedep-bdr-reaction  (head 09f3f2ef2)
```
09f3f2ef2 2026-12-22 Add a -flux option to ex50, ex51, ex50p and ex51p
fd596eda5 2026-12-22 Make the per-step boundary flux of Evolution/BlockEvolution switchable
a2647cc62 2026-12-22 Extend the [BdrReaction] tests to reactions, nodal fluxes and markers
0008d651b 2026-12-22 Reduce the ConservativeFlux of ParTimeDepNonlinearForm over all ranks
a5525731d 2026-12-22 Add boundary reactions and nodal boundary fluxes to the time-dependent forms
1d572e644 2026-12-22 Add [BdrReaction] unit tests for the time-dependent boundary fluxes
1f8a8a81e 2026-12-22 Merge add-time-dep-nlform (L0 fixes, 5a98a8483) into timedep-bdr-reaction
   parents: edf39a4fa 5a98a8483
```
## tudship-hdiv-merge  (head 838643cfc)
```
838643cfc 2026-12-22 Merge surface-weight-accuracy-dev (from /hdd/ido/fork/mfem) into tudship
   parents: 2ebfa8e06 4958999f8
2ebfa8e06 2026-12-22 Merge rbvms-ls-hdiv-par-dev (from /hdd/ido/fork/mfem) into tudship
   parents: c30dfc34c d36223045
```
## tudship-next  (head f96125b0e)
```
f96125b0e 2026-12-22 Merge timedep-bdr-reaction (L4) into tudship-next
   parents: 285a460d6 09f3f2ef2
285a460d6 2026-12-22 Merge ceed-timedep-rbvms (G) into tudship-next
   parents: 5c7a81a4d ff9498ece
5c7a81a4d 2026-12-22 Merge nurbs-hdiv-hessian (L5) into tudship-next
   parents: 74fd51e2a 1a22511df
74fd51e2a 2026-12-22 Merge ode-adaptive-genalpha (L3) into tudship-next
   parents: 971dc66b7 26e3de95d
971dc66b7 2026-12-22 Merge nurbs-periodic-smooth (L2) into tudship-next
   parents: 2965db2a8 32f39b661
2965db2a8 2026-12-22 Merge evolution-consistent-start (L1) into tudship-next
   parents: 9f73648aa ceb288bdf
9f73648aa 2026-12-22 Merge L0 PR (add-time-dep-nlform, 5a98a8483a) into tudship-next
   parents: 838643cfc 5a98a8483
```
