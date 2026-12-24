// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC. Produced
// at the Lawrence Livermore National Laboratory. All Rights reserved. See files
// LICENSE and NOTICE for details. LLNL-CODE-806117.
//
// This file is part of the MFEM library. For more information and source code
// availability visit https://mfem.org.
//
// MFEM is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license. We welcome feedback and contributions, see file
// CONTRIBUTING.md for details.

#ifndef SHAKIB_INTEGRATOR_HPP
#define SHAKIB_INTEGRATOR_HPP

#include "mfem.hpp"
#include "qf_shakib.h"
#include <vector>

namespace shakib
{

using namespace mfem;

/// Prescribed-quantity bits of a nodal boundary condition, PLAN.md 6.1.
enum { BC_RHO = 1, BC_U1 = 2, BC_U2 = 4, BC_T = 8, BC_P = 16 };

/** Nodal constraints in any variable set ([S] section 5.1, PLAN.md 6.1).

    At a constrained node, some components of Y are dependent: Y_d =
    phi(Y_f; g), where g are the prescribed primitive values (rho, u1, u2, T,
    p). phi is evaluated by a local Newton iteration on q_k(Y) = g_k and its
    derivative by the implicit function theorem, so one code serves all
    variable sets and all combinations of prescribed quantities. The
    integrators overwrite the dependent components of the element state by
    phi, and return S^T R^e and S^T J^e S, S = dY/dY_f. The dependent
    components are essential dofs of the form (rows replaced by the
    identity). This acts per node and is not part of the pointwise layer. */
class Constraints
{
public:
   struct NodeBC { int mask; int prio; double g[5]; };

   Constraints(const ShkParams &P_) : P(P_) { }

   /// Equations kept at constrained nodes. 1 (default): the raw equations
   /// of the free slots (slot 1 = mass, 2-3 = momentum, 4 = energy), so the
   /// reactions of the dependent rows are the physical boundary fluxes;
   /// J_red = J(free rows) S. 0: S^T R, S^T J S (test functions in the
   /// constrained variation space). Both agree when the free columns of S
   /// are unit vectors (all V and primitive-set masks with u, T prescribed).
   int rows = 1;

   void SetSize(int n) { idx.assign(n, -1); bc.clear(); }
   int Size() const { return (int) idx.size(); }

   /// Set the condition of scalar dof @a i (kept if @a prio is lower than
   /// the existing one).
   void Set(int i, int mask, int prio, const double g[5]);

   bool Has(int i) const { return i >= 0 && i < (int) idx.size() && idx[i] >= 0; }
   const NodeBC &Get(int i) const { return bc[idx[i]]; }

   /// Dependent slots of a mask (returns their number).
   int DepSlots(int mask, int dep[4]) const;

   /** Overwrite the dependent components of the nodal state @a Y and return
       S = dY/dY (4x4; identity for free components, zero columns for the
       dependent ones). Returns false if the local Newton failed. */
   bool Apply(int i, double Y[4], double S[4][4]) const;

   /// Essential local vdof markers per block (sizes of the block spaces).
   void MarkEssential(const Array<FiniteElementSpace*> &fes,
                      Array<Array<int>*> &marker) const;

private:
   const ShkParams &P;
   std::vector<int> idx;
   std::vector<NodeBC> bc;
};

/// Shared element gather/scatter of the Shakib integrators (3 blocks:
/// Y_0 scalar, (Y_1, Y_2) vdim 2, Y_3 scalar; all on the same H1 space).
class IntegratorBase : public BlockTimeDepNonlinearFormIntegrator
{
protected:
   ShkParams &P;
   FiniteElementSpace *fes0;       ///< block-0 space (for element dofs)
   const Constraints *cons = nullptr;
   int nd = 0;
   DenseMatrix Ye, Yo;             ///< nodal new and old states (nd x 4)
   std::vector<double> Sn;         ///< nodal S matrices (nd x 16)
   std::vector<int> hasS;
   Array<int> dofs;
   Vector shape;
   DenseMatrix dshape;

   /// Gather the element states; apply the constraints.
   void Gather(int elem, const Array<const FiniteElement *> &el,
               const Array<const Vector *> &elfun,
               const Array<const Vector *> &elrate);
   /// Apply S^T to the nodal residual (nd x 4, row a = node) and scatter.
   void ScatterVec(DenseMatrix &Re, const Array<Vector *> &elvec);
   /// Apply S^T K S (K: 4nd x 4nd, index 4a+c) and scatter.
   void ScatterMat(DenseMatrix &Ke, const Array2D<DenseMatrix *> &elmats);

public:
   IntegratorBase(ShkParams &P_, FiniteElementSpace *fes0_)
      : P(P_), fes0(fes0_) { }
   void SetConstraints(const Constraints *c) { cons = c; }
};

/// Volume terms of the constant-in-time slab [S](4.23)/dt, [H](14).
class SlabConstIntegrator : public IntegratorBase
{
   int qorder;
   DenseMatrix Re, Ke;
   /// Statistics of the last residual evaluation
   double nu_max = 0.0;
   int fail = 0;
public:
   SlabConstIntegrator(ShkParams &P_, FiniteElementSpace *fes0_, int qorder_)
      : IntegratorBase(P_, fes0_), qorder(qorder_) { }

   void AssembleElementVector(const Array<const FiniteElement *> &el,
                              ElementTransformation &Tr,
                              const Array<const Vector *> &elfun,
                              const Array<const Vector *> &elrate,
                              const Array<Vector *> &elvec) override;

   void AssembleElementGrad(const Array<const FiniteElement*> &el,
                            ElementTransformation &Tr,
                            const Array<const Vector *> &elfun,
                            const Array<const Vector *> &elrate,
                            const Array2D<DenseMatrix *> &elmats) override;

   double NuMax() const { return nu_max; }
   void ResetStats() { nu_max = 0.0; fail = 0; }
   int Failures() const { return fail; }

   /** libCEED path (BlockTimeDepNonlinearForm::UseCeed()): the QFunctions of
       qf_shakib_ceed.h on the same quadrature rule. The nodal constraints act
       through the L-vector maps of the info (map_state: phi and the old state
       x - dt k; map_dir: S d; map_out: S^T R for -crows 0), as Gather(),
       ScatterVec() and ScatterMat() do per element on the CPU. The
       statistics (NuMax(), Failures()) are not available on this path. */
   bool GetCeedInfo(const Array<FiniteElementSpace *> &fes,
                    ceed::TimeDepIntegratorInfo &info) override;

private:
   std::vector<char> ceed_ctx;     ///< ShkCeedContext
   /// L-vector positions of the 4 components of every scalar dof
   std::vector<int> lpos;
   /// Nodal S of the constrained nodes at the last residual / linearization
   std::vector<double> S_res, S_lin;
   void CeedMapState(bool jac, real_t dt_, const Vector &x, const Vector &k,
                     Vector &xm, Vector &km);
   void CeedMapDir(const Vector &d, Vector &dm) const;
   void CeedMapOut(bool jac, Vector &r) const;
};

/// Boundary integral [S](4.23) last term, with natural data (5.32)-(5.39).
class BoundaryIntegrator : public IntegratorBase
{
   std::vector<ShkBdrData> data;   ///< per boundary attribute (index attr-1)
   DenseMatrix Re, Ke;
public:
   BoundaryIntegrator(ShkParams &P_, FiniteElementSpace *fes0_, int nattr)
      : IntegratorBase(P_, fes0_), data(nattr)
   {
      for (auto &d : data) { d = ShkBdrData{0, 0, 0, 0, 0.0}; }
   }
   ShkBdrData &Data(int attr) { return data[attr-1]; }

   void AssembleFaceVector(const Array<const FiniteElement *> &el1,
                           const Array<const FiniteElement *> &el2,
                           FaceElementTransformations &Tr,
                           const Array<const Vector *> &elfun,
                           const Array<const Vector *> &elrate,
                           const Array<Vector *> &elvect) override;

   void AssembleFaceGrad(const Array<const FiniteElement *>&el1,
                         const Array<const FiniteElement *>&el2,
                         FaceElementTransformations &Tr,
                         const Array<const Vector *> &elfun,
                         const Array<const Vector *> &elrate,
                         const Array2D<DenseMatrix *> &elmats) override;
};

} // namespace shakib

#endif
