# astyle check of each branch's own changed C/C++ files

Method: for each branch, the `.cpp/.hpp/.h` files touched by its own non-merge commits
(excluding commits reachable from its parent branch(es), see `branch-scope.md`) were taken at
the branch head and formatted with astyle 3.1 and `config/mfem.astylerc`. A file counts as
"not clean" if astyle changes it. Run on 2026-12-24.

Caveat: `rbvms-ls/rbvms-ls.cpp` is already not astyle-clean on `tudship` (checked), so it is an
inherited issue on `mfem/rbvms-ls-hdiv-dev`, `nurbs-redesign`, `small-fixes`, `rbvms-ls-ceed`.

The only **library** file that is not clean is `fem/ceed/interface/timedep.cpp` on
`repro-cahnHilliard-ceed` and `repro-kdvns-ceed`: two over-long lines (405-406), both from the
"test functions with Hessians" commit (08ac2eaf3 / 2559acb96). Fix: `make style`.

```
ceed-timedep-rbvms: 0/29 files not astyle-clean:
evolution-consistent-start: 0/7 files not astyle-clean:
mfem/linear-cut-intrules-dev: 0/3 files not astyle-clean:
mfem/rbvms-ls-hdiv-dev: 1/5 files not astyle-clean: rbvms-ls/rbvms-ls.cpp
mfem/rbvms-ls-hdiv-par-dev: 0/9 files not astyle-clean:
mfem/rbvms-ls-hdiv-sharp-dev: 0/5 files not astyle-clean:
mfem/rbvms-ls-hdiv-split-dev: 0/4 files not astyle-clean:
mfem/rbvms-ls-split-output-dev: 0/4 files not astyle-clean:
mfem/split-cut-intrules-dev: 0/4 files not astyle-clean:
mfem/split-elements-dev: 0/7 files not astyle-clean:
mfem/split-intrules-dev: 0/3 files not astyle-clean:
mfem/surface-weight-accuracy-dev: 0/8 files not astyle-clean:
nurbs-hdiv-hessian: 0/7 files not astyle-clean:
nurbs-patch-pa-fixes: 0/6 files not astyle-clean:
nurbs-periodic-smooth: 0/5 files not astyle-clean:
nurbs-proj-submesh: 0/21 files not astyle-clean:
nurbs-quadrature: 0/5 files not astyle-clean:
nurbs-redesign: 1/119 files not astyle-clean: rbvms-ls/rbvms-ls.cpp
ode-adaptive-genalpha: 0/5 files not astyle-clean:
radaptive: 1/4 files not astyle-clean: radaptive/radaptive.cpp
rbvms-hdiv-ceed: 0/17 files not astyle-clean:
rbvms-ls-ceed: 3/12 files not astyle-clean: rbvms-ls/integrator.hpp rbvms-ls/rbvms-ls.cpp rbvms-ls/test/ref_integrator.hpp
rbvms-ls-hdiv-ceed: 1/14 files not astyle-clean: rbvms-ls/test/rbvms_ls_hdiv_test.cpp
repro-cahnHilliard: 3/7 files not astyle-clean: cahnHilliard/cahn-hilliard.cpp cahnHilliard/integrator.cpp cahnHilliard/monitor.cpp
repro-cahnHilliard-ceed: 3/10 files not astyle-clean: cahnHilliard/cahn-hilliard.cpp cahnHilliard/integrator.cpp fem/ceed/interface/timedep.cpp
repro-kdvns: 0/8 files not astyle-clean:
repro-kdvns-ceed: 1/13 files not astyle-clean: fem/ceed/interface/timedep.cpp
repro-shakib: 4/7 files not astyle-clean: shakib/cases.hpp shakib/shakib.cpp shakib/shakib_qf_test.cpp shakib/shakib-s1.cpp
repro-shakib-ceed: 1/8 files not astyle-clean: shakib/shakib.cpp
repro-vapor: 3/8 files not astyle-clean: vapor/mms.hpp vapor/qf_vapor.h vapor/vapor.cpp
repro-vapor-ceed: 0/7 files not astyle-clean:
small-fixes: 1/7 files not astyle-clean: rbvms-ls/rbvms-ls.cpp
timedep-bdr-reaction: 0/17 files not astyle-clean:
```
