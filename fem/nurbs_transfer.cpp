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

#include "nurbs_transfer.hpp"
#include "bilinearform.hpp"
#include "bilininteg.hpp"
#include "fe_coll.hpp"
#include "intrules.hpp"
#ifdef MFEM_USE_MPI
#include "pbilinearform.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <vector>

namespace mfem
{

namespace
{

/// Global information about a (Par)FiniteElementSpace with a NURBS basis.
struct NURBSSpaceInfo
{
   const FiniteElementSpace *fes = nullptr;
#ifdef MFEM_USE_MPI
   const ParFiniteElementSpace *pfes = nullptr;
#endif
   int vdim = 1;
   int ntdof = 0; ///< Total number of global scalar DOFs.
   std::unique_ptr<NURBSPatchEvaluator> eval;
   /// Global vector DOF g*vdim + c -> global true DOF.
   std::vector<long long> g2t;
   /// Global vector DOF g*vdim + c -> local true DOF on this rank, or -1.
   std::vector<int> g2lt;

   void Init(const FiniteElementSpace &fes_)
   {
      fes = &fes_;
      const NURBSExtension *ext = fes->GetNURBSext();
      MFEM_VERIFY(ext && dynamic_cast<const NURBSFECollection*>(fes->FEColl()),
                  "Not a NURBS space.");
      MFEM_VERIFY(!ext->NonconformingPatches(),
                  "Nonconforming patch topologies are not supported.");
      vdim = fes->GetVDim();
      ntdof = ext->GetNTotalDof();
#ifdef MFEM_USE_MPI
      pfes = dynamic_cast<const ParFiniteElementSpace*>(fes);
#endif
      Vector gw(ntdof);
      gw = 0.0;
      g2t.assign(size_t(ntdof)*vdim, -1);
      g2lt.assign(size_t(ntdof)*vdim, -1);
      const Vector &w = ext->GetWeights();
      for (int g = 0; g < ntdof; g++)
      {
         const int a = ext->GetActiveDof(g);
         if (a <= 0) { continue; }
         const int l = a - 1;
         gw(g) = w(l);
         for (int c = 0; c < vdim; c++)
         {
            const int vl = fes->DofToVDof(l, c);
            const size_t gc = size_t(g)*vdim + c;
#ifdef MFEM_USE_MPI
            if (pfes)
            {
               const int lt = pfes->GetLocalTDofNumber(vl);
               if (lt >= 0)
               {
                  g2lt[gc] = lt;
                  g2t[gc] = pfes->GetGlobalTDofNumber(vl);
               }
               continue;
            }
#endif
            g2lt[gc] = vl;
            g2t[gc] = vl;
         }
      }
#ifdef MFEM_USE_MPI
      if (pfes)
      {
         MPI_Comm comm = pfes->GetComm();
         MPI_Allreduce(MPI_IN_PLACE, gw.GetData(), ntdof,
                       MPITypeMap<real_t>::mpi_type, MPI_MAX, comm);
         MPI_Allreduce(MPI_IN_PLACE, g2t.data(), int(g2t.size()),
                       MPI_LONG_LONG, MPI_MAX, comm);
      }
#endif
      eval.reset(new NURBSPatchEvaluator(*ext, &gw));
   }

   bool Parallel() const
   {
#ifdef MFEM_USE_MPI
      return pfes != nullptr;
#else
      return false;
#endif
   }

   int TrueVSize() const { return fes->GetTrueVSize(); }
};

/// Sparse rows with global column indices, used to assemble matrices.
struct GlobalRows
{
   std::vector<std::vector<std::pair<long long, real_t>>> rows;

   explicit GlobalRows(int nrows) : rows(nrows) { }

   void Add(int r, long long c, real_t v) { rows[r].emplace_back(c, v); }

   /** Make the matrix with the rows of this object, which are either the true
       DOFs (@a true_rows) or the local DOFs of @a row_space, and the global
       true-DOF columns of @a col_space. Entries with the same row and column
       are summed. */
   Operator *MakeMatrix(const NURBSSpaceInfo &row_space, bool true_rows,
                        const NURBSSpaceInfo &col_space)
   {
      const int nrows = int(rows.size());
      Array<int> I(nrows + 1);
      std::vector<long long> J;
      std::vector<real_t> V;
      I[0] = 0;
      for (int r = 0; r < nrows; r++)
      {
         auto &row = rows[r];
         std::sort(row.begin(), row.end(),
                   [](const std::pair<long long, real_t> &a,
                      const std::pair<long long, real_t> &b)
         { return a.first < b.first; });
         for (size_t k = 0; k < row.size(); k++)
         {
            if (k > 0 && row[k].first == row[k-1].first)
            {
               V.back() += row[k].second;
               continue;
            }
            J.push_back(row[k].first);
            V.push_back(row[k].second);
         }
         I[r+1] = int(J.size());
      }

#ifdef MFEM_USE_MPI
      if (row_space.Parallel())
      {
         const ParFiniteElementSpace &rfes = *row_space.pfes;
         const ParFiniteElementSpace &cfes = *col_space.pfes;
         Array<HYPRE_BigInt> HJ(int(J.size()));
         for (int k = 0; k < HJ.Size(); k++) { HJ[k] = HYPRE_BigInt(J[k]); }
         return new HypreParMatrix(
                   rfes.GetComm(), nrows,
                   true_rows ? rfes.GlobalTrueVSize() : rfes.GlobalVSize(),
                   cfes.GlobalTrueVSize(), I.GetData(), HJ.GetData(), V.data(),
                   true_rows ? rfes.GetTrueDofOffsets() : rfes.GetDofOffsets(),
                   cfes.GetTrueDofOffsets());
      }
#endif
      MFEM_CONTRACT_VAR(true_rows);
      const int ncols = col_space.TrueVSize();
      SparseMatrix *A = new SparseMatrix(nrows, ncols);
      for (int r = 0; r < nrows; r++)
      {
         for (int k = I[r]; k < I[r+1]; k++) { A->Set(r, int(J[k]), V[k]); }
      }
      A->Finalize();
      return A;
   }
};

/// Forward L2 projection y = M^{-1} G x, with transpose G^t M^{-1}.
class L2ProjectionOperator : public Operator
{
   const Operator &G;
   const Solver &M_inv;
   mutable Vector z;
public:
   L2ProjectionOperator(const Operator &G_, const Solver &M_inv_)
      : Operator(G_.Height(), G_.Width()), G(G_), M_inv(M_inv_),
        z(G_.Height()) { }

   void Mult(const Vector &x, Vector &y) const override
   {
      G.Mult(x, z);
      M_inv.Mult(z, y);
   }

   void MultTranspose(const Vector &x, Vector &y) const override
   {
      M_inv.Mult(x, z);
      G.MultTranspose(z, y);
   }
};

/// The operator F^t M F, with F and M given as operators.
class NormalOperator : public Operator
{
   const Operator &F, &M;
   mutable Vector t1, t2;
public:
   NormalOperator(const Operator &F_, const Operator &M_)
      : Operator(F_.Width()), F(F_), M(M_), t1(F_.Height()), t2(F_.Height()) { }

   void Mult(const Vector &x, Vector &y) const override
   {
      F.Mult(x, t1);
      M.Mult(t1, t2);
      F.MultTranspose(t2, y);
   }
};

/// The left inverse B = S^{-1} F^t M of F, with S^{-1} = (F^t M F)^{-1}.
class LeftInverseOperator : public Operator
{
   const Operator &F, &M;
   const Solver &S_inv;
   mutable Vector t1, t2;
public:
   LeftInverseOperator(const Operator &F_, const Operator &M_,
                       const Solver &S_inv_)
      : Operator(F_.Width(), F_.Height()), F(F_), M(M_), S_inv(S_inv_),
        t1(F_.Height()), t2(F_.Width()) { }

   void Mult(const Vector &x, Vector &y) const override
   {
      M.Mult(x, t1);
      F.MultTranspose(t1, t2);
      S_inv.Mult(t2, y);
   }
};

/// A preconditioner that ignores SetOperator(), wrapping a solver for another
/// operator.
class FixedPreconditioner : public Solver
{
   std::unique_ptr<Solver> prec;
public:
   explicit FixedPreconditioner(Solver *prec_)
      : Solver(prec_->Height(), prec_->Width()), prec(prec_) { }

   void SetOperator(const Operator &) override { }

   void Mult(const Vector &x, Vector &y) const override { prec->Mult(x, y); }
};

} // anonymous namespace

class NURBSGridTransfer::Data
{
public:
   NURBSSpaceInfo ho, lo;

   OperatorHandle Pi; ///< True-DOF interpolation matrix.
   OperatorHandle M;  ///< True-DOF range mass matrix.
   OperatorHandle G;  ///< True-DOF mixed mass matrix.

   std::unique_ptr<Solver> M_prec;
   std::unique_ptr<CGSolver> M_inv;
   std::unique_ptr<Operator> L2;

   OperatorHandle S_I; ///< Pi^t M Pi
   OperatorHandle S; ///< F^t M F
   std::unique_ptr<Solver> S_prec;
   std::unique_ptr<CGSolver> S_inv;

   OperatorHandle E;  ///< Range to domain true-DOF permutation.
   OperatorHandle AE; ///< Pi E or G E.
   std::unique_ptr<Solver> A_prec;
   std::unique_ptr<GMRESSolver> A_inv;

   /// Whether the two spaces have the same global DOFs (the same number of
   /// control points in each patch and direction).
   bool SameDofs() const
   {
      if (ho.ntdof != lo.ntdof) { return false; }
      for (int p = 0; p < ho.eval->GetNP(); p++)
      {
         for (int k = 0; k < ho.eval->Dimension(); k++)
         {
            if (ho.eval->GetKnotVector(p, k).GetNCP() !=
                lo.eval->GetKnotVector(p, k).GetNCP()) { return false; }
         }
      }
      return true;
   }

   /// Build E, with E(t_ho(g), t_lo(g)) = 1 for all global vector DOFs g.
   void BuildPermutation()
   {
      if (E.Ptr()) { return; }
      GlobalRows rows(ho.TrueVSize());
      for (size_t g = 0; g < ho.g2lt.size(); g++)
      {
         if (ho.g2lt[g] >= 0) { rows.Add(ho.g2lt[g], lo.g2t[g], 1.0); }
      }
      E.Reset(rows.MakeMatrix(ho, true, lo));
   }

   static long long GlobalTrueSize(const NURBSSpaceInfo &s)
   {
#ifdef MFEM_USE_MPI
      if (s.Parallel()) { return s.pfes->GlobalTrueVSize(); }
#endif
      return s.fes->GetTrueVSize();
   }

   std::unique_ptr<GMRESSolver> NewGMRES() const
   {
#ifdef MFEM_USE_MPI
      if (ho.Parallel())
      {
         return std::unique_ptr<GMRESSolver>(new GMRESSolver(ho.pfes->GetComm()));
      }
#endif
      return std::unique_ptr<GMRESSolver>(new GMRESSolver);
   }

   std::unique_ptr<CGSolver> NewCG() const
   {
#ifdef MFEM_USE_MPI
      if (ho.Parallel())
      {
         return std::unique_ptr<CGSolver>(new CGSolver(ho.pfes->GetComm()));
      }
#endif
      return std::unique_ptr<CGSolver>(new CGSolver);
   }

   std::unique_ptr<Solver> NewJacobi(const Operator &A) const
   {
#ifdef MFEM_USE_MPI
      if (ho.Parallel())
      {
         auto *h = dynamic_cast<const HypreParMatrix*>(&A);
         MFEM_VERIFY(h, "internal error");
         return std::unique_ptr<Solver>(
                   new HypreSmoother(*const_cast<HypreParMatrix*>(h),
                                     HypreSmoother::Jacobi));
      }
#endif
      auto *s = dynamic_cast<const SparseMatrix*>(&A);
      MFEM_VERIFY(s, "internal error");
      return std::unique_ptr<Solver>(new DSmoother(*s));
   }
};

NURBSGridTransfer::NURBSGridTransfer(FiniteElementSpace &ho_fes,
                                     FiniteElementSpace &lo_fes,
                                     Method method_)
   : GridTransfer(ho_fes, lo_fes), method(method_), data(new Data)
{
   Setup();
}

NURBSGridTransfer::~NURBSGridTransfer() = default;

void NURBSGridTransfer::SetSolverOptions(real_t rtol, real_t atol, int maxit,
                                         int print_lvl)
{
   rel_tol = rtol;
   abs_tol = atol;
   max_iter = maxit;
   print_level = print_lvl;
}

void NURBSGridTransfer::Setup()
{
   data->ho.Init(dom_fes);
   data->lo.Init(ran_fes);
   const NURBSSpaceInfo &ho = data->ho, &lo = data->lo;
   MFEM_VERIFY(ho.Parallel() == lo.Parallel(),
               "The spaces must be both serial or both parallel.");
   MFEM_VERIFY(ho.vdim == lo.vdim, "The spaces have different vdim.");
   const NURBSPatchEvaluator &he = *ho.eval, &le = *lo.eval;
   MFEM_VERIFY(he.Dimension() == le.Dimension() && he.GetNP() == le.GetNP(),
               "The meshes have different patch topologies.");
   for (int p = 0; p < he.GetNP(); p++)
   {
      for (int d = 0; d < he.Dimension(); d++)
      {
         const KnotVector &hk = he.GetKnotVector(p, d);
         const KnotVector &lk = le.GetKnotVector(p, d);
         const real_t h0 = hk[0], h1 = hk[hk.Size() - 1];
         const real_t l0 = lk[0], l1 = lk[lk.Size() - 1];
         const real_t tol = 1e-12*(h1 - h0);
         MFEM_VERIFY(std::abs(h0 - l0) <= tol && std::abs(h1 - l1) <= tol,
                     "Patch " << p << " has different parameter domains in "
                     "direction " << d << ": [" << h0 << ", " << h1 << "] and ["
                     << l0 << ", " << l1 << "].");
      }
   }
}

void NURBSGridTransfer::BuildInterpolation()
{
   if (data->Pi.Ptr()) { return; }
   const NURBSSpaceInfo &ho = data->ho, &lo = data->lo;
   const NURBSPatchEvaluator &he = *ho.eval, &le = *lo.eval;
   const int dim = he.Dimension(), vdim = ho.vdim;

   GlobalRows rows(lo.TrueVSize());
   std::vector<bool> done(lo.ntdof, false);
   Array<int> dofs;
   Vector shape;
   for (int p = 0; p < le.GetNP(); p++)
   {
      int n[3] = {1, 1, 1};
      for (int d = 0; d < dim; d++)
      {
         MFEM_VERIFY(le.GetKnotVector(p, d).GetOrder() == 1,
                     "Interpolation requires a range space of order 1.");
         n[d] = le.GetKnotVector(p, d).GetNCP();
      }
      const Array<int> &pdofs = le.GetPatchDofs(p);
      for (int l = 0; l < pdofs.Size(); l++)
      {
         const int g = pdofs[l];
         if (done[g]) { continue; }
         done[g] = true;
         if (lo.g2lt[size_t(g)*vdim] < 0) { continue; } // not owned
         const int ijk[3] = {l % n[0], (l / n[0]) % n[1], l / (n[0]*n[1])};
         real_t u[3];
         for (int d = 0; d < dim; d++)
         {
            // The node of a linear basis function is its Greville point.
            u[d] = le.GetKnotVector(p, d).GetGreville(ijk[d]);
         }
         he.CalcShape(p, u, dofs, shape);
         for (int c = 0; c < vdim; c++)
         {
            const int r = lo.g2lt[size_t(g)*vdim + c];
            for (int i = 0; i < dofs.Size(); i++)
            {
               const long long col = ho.g2t[size_t(dofs[i])*vdim + c];
               MFEM_ASSERT(col >= 0, "internal error");
               rows.Add(r, col, shape(i));
            }
         }
      }
   }
   data->Pi.Reset(rows.MakeMatrix(lo, true, ho));
}

void NURBSGridTransfer::BuildMassMatrices()
{
   if (data->G.Ptr()) { return; }
   const NURBSSpaceInfo &ho = data->ho, &lo = data->lo;
   const NURBSPatchEvaluator &he = *ho.eval, &le = *lo.eval;
   const int dim = he.Dimension(), vdim = ho.vdim;
   FiniteElementSpace &lo_fes = ran_fes;
   Mesh &lo_mesh = *lo_fes.GetMesh();
   const NURBSExtension &lo_ext = *lo_fes.GetNURBSext();

   // Range mass matrix.
   {
      // VectorMassIntegrator takes vdim from its coefficient, not the space.
      Vector one(vdim);
      one = 1.0;
      VectorConstantCoefficient one_coeff(one);
      BilinearFormIntegrator *integ = (vdim > 1)
                                      ? static_cast<BilinearFormIntegrator*>(
                                         new VectorMassIntegrator(one_coeff))
                                      : static_cast<BilinearFormIntegrator*>(new MassIntegrator);
#ifdef MFEM_USE_MPI
      if (lo.Parallel())
      {
         ParBilinearForm m(const_cast<ParFiniteElementSpace*>(lo.pfes));
         m.AddDomainIntegrator(integ);
         m.Assemble();
         m.Finalize();
         data->M.Reset(m.ParallelAssemble());
      }
      else
#endif
      {
         BilinearForm m(&lo_fes);
         m.AddDomainIntegrator(integ);
         m.Assemble();
         m.Finalize();
         data->M.Reset(m.LoseMat());
      }
   }

   // Mixed mass matrix: local DOF rows of the range space, global true DOF
   // columns of the domain space. The range elements are split at the knots of
   // the domain space, so that the domain basis is smooth in each sub-cell.
   GlobalRows rows(lo_fes.GetVSize());
   Array<int> ijk(std::max(2, dim)), lo_dofs, ho_dofs, elem_ho_dofs;
   std::vector<real_t> elem_mat; // column-major, nld rows
   Vector lo_shape, ho_shape;
   std::vector<real_t> x1d[3], w1d[3];
   IntegrationRule ir;
   for (int e = 0; e < lo_mesh.GetNE(); e++)
   {
      const int p = lo_ext.GetElementPatch(e);
      lo_ext.GetElementIJK(e, ijk);
      real_t a[3] = {0, 0, 0}, b[3] = {1, 1, 1};
      int nq[3] = {1, 1, 1};
      for (int d = 0; d < 3; d++) { x1d[d].assign(1, 0.0); w1d[d].assign(1, 1.0); }
      for (int d = 0; d < dim; d++)
      {
         const KnotVector &lk = le.GetKnotVector(p, d);
         const KnotVector &hk = he.GetKnotVector(p, d);
         const int s = ijk[d] + lk.GetOrder();
         a[d] = lk[s];
         b[d] = lk[s+1];
         // Breakpoints: the element ends and the domain knots inside.
         std::vector<real_t> bp(1, a[d]);
         for (int k = 0; k < hk.Size(); k++)
         {
            if (hk[k] > bp.back() && hk[k] < b[d]) { bp.push_back(hk[k]); }
         }
         bp.push_back(b[d]);
         // Per direction, the integrand is a product of the two bases (orders
         // of hk and lk) and the Jacobian determinant of the range mesh.
         const int order = hk.GetOrder() + 2*lk.GetOrder() + dim - 1;
         const IntegrationRule &ir1 = IntRules.Get(Geometry::SEGMENT, order);
         x1d[d].clear();
         w1d[d].clear();
         for (size_t k = 0; k + 1 < bp.size(); k++)
         {
            const real_t len = bp[k+1] - bp[k];
            for (int q = 0; q < ir1.GetNPoints(); q++)
            {
               const IntegrationPoint &ip1 = ir1.IntPoint(q);
               x1d[d].push_back((bp[k] + len*ip1.x - a[d])/(b[d] - a[d]));
               w1d[d].push_back(ip1.weight*len/(b[d] - a[d]));
            }
         }
         nq[d] = int(x1d[d].size());
      }
      ir.SetSize(nq[0]*nq[1]*nq[2]);
      for (int k = 0, q = 0; k < nq[2]; k++)
      {
         for (int j = 0; j < nq[1]; j++)
         {
            for (int i = 0; i < nq[0]; i++, q++)
            {
               IntegrationPoint &ip = ir.IntPoint(q);
               ip.Set(x1d[0][i], x1d[1][j], x1d[2][k],
                      w1d[0][i]*w1d[1][j]*w1d[2][k]);
            }
         }
      }

      ElementTransformation *T = lo_mesh.GetElementTransformation(e);
      const FiniteElement *fe = lo_fes.GetFE(e);
      lo_fes.GetElementDofs(e, lo_dofs);
      const int nld = lo_dofs.Size();
      lo_shape.SetSize(nld);
      // Element matrix over the union of the domain DOFs in the element.
      elem_ho_dofs.SetSize(0);
      elem_mat.clear();
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         T->SetIntPoint(&ip);
         const real_t w = ip.weight*T->Weight();
         fe->CalcShape(ip, lo_shape);
         const real_t xq[3] = {ip.x, ip.y, ip.z};
         real_t u[3];
         for (int d = 0; d < dim; d++) { u[d] = a[d] + xq[d]*(b[d] - a[d]); }
         he.CalcShape(p, u, ho_dofs, ho_shape);
         for (int j = 0; j < ho_dofs.Size(); j++)
         {
            int jl = elem_ho_dofs.Find(ho_dofs[j]);
            if (jl < 0)
            {
               jl = elem_ho_dofs.Append(ho_dofs[j]) - 1;
               elem_mat.resize(size_t(jl + 1)*nld, 0.0);
            }
            const real_t wj = w*ho_shape(j);
            real_t *col = elem_mat.data() + size_t(jl)*nld;
            for (int i = 0; i < nld; i++) { col[i] += wj*lo_shape(i); }
         }
      }
      for (int c = 0; c < vdim; c++)
      {
         for (int i = 0; i < nld; i++)
         {
            const int r = lo_fes.DofToVDof(lo_dofs[i], c);
            for (int j = 0; j < elem_ho_dofs.Size(); j++)
            {
               rows.Add(r, ho.g2t[size_t(elem_ho_dofs[j])*vdim + c],
                        elem_mat[size_t(j)*nld + i]);
            }
         }
      }
   }

#ifdef MFEM_USE_MPI
   if (lo.Parallel())
   {
      std::unique_ptr<Operator> G_l(rows.MakeMatrix(lo, false, ho));
      HypreParMatrix *P = lo.pfes->Dof_TrueDof_Matrix();
      std::unique_ptr<HypreParMatrix> Pt(P->Transpose());
      data->G.Reset(ParMult(Pt.get(), static_cast<HypreParMatrix*>(G_l.get()),
                            true));
   }
   else
#endif
   {
      data->G.Reset(rows.MakeMatrix(lo, false, ho));
   }

   data->M_prec = data->NewJacobi(*data->M);
   data->M_inv = data->NewCG();
   data->M_inv->SetOperator(*data->M);
   data->M_inv->SetPreconditioner(*data->M_prec);
   data->M_inv->SetRelTol(rel_tol);
   data->M_inv->SetAbsTol(abs_tol);
   data->M_inv->SetMaxIter(max_iter);
   data->M_inv->SetPrintLevel(print_level);
   data->M_inv->iterative_mode = false;
}

const Operator &NURBSGridTransfer::GetInterpolationMatrix()
{
   BuildInterpolation();
   return *data->Pi;
}

const Operator &NURBSGridTransfer::GetMixedMassMatrix()
{
   BuildMassMatrices();
   return *data->G;
}

const Operator &NURBSGridTransfer::GetMassMatrix()
{
   BuildMassMatrices();
   return *data->M;
}

const Operator &NURBSGridTransfer::TrueForwardOperator()
{
   if (F_t.Ptr()) { return *F_t; }
   if (method == Method::INTERPOLATION)
   {
      BuildInterpolation();
      F_t.Reset(data->Pi.Ptr(), false);
   }
   else
   {
      BuildMassMatrices();
      data->L2.reset(new L2ProjectionOperator(*data->G, *data->M_inv));
      F_t.Reset(data->L2.get(), false);
   }
   return *F_t;
}

const Operator &NURBSGridTransfer::TrueBackwardOperator()
{
   if (B_t.Ptr()) { return *B_t; }
   const Operator &Ft = TrueForwardOperator();
   BuildMassMatrices();
   Data &d = *data;

   if (d.SameDofs())
   {
      // Square F: B = F^{-1}, i.e. Pi^{-1} or G^{-1} M. The two spaces have
      // the same global DOFs, but their true DOFs can be distributed
      // differently. With the permutation E from the range true-DOF layout to
      // the domain true-DOF layout of the same DOFs, solve the (locally
      // square) system A E z = x with GMRES and a Jacobi preconditioner, A =
      // Pi or G, and set y = E z.
      const Operator &A = (method == Method::INTERPOLATION) ?
                          static_cast<const Operator&>(GetInterpolationMatrix()) : *d.G;
      d.BuildPermutation();
#ifdef MFEM_USE_MPI
      if (d.ho.Parallel())
      {
         d.AE.Reset(ParMult(static_cast<const HypreParMatrix*>(&A),
                            d.E.As<HypreParMatrix>(), true));
      }
      else
#endif
      {
         d.AE.Reset(Mult(*static_cast<const SparseMatrix*>(&A),
                         *d.E.As<SparseMatrix>()));
      }
      d.A_prec = d.NewJacobi(*d.AE);
      d.A_inv = d.NewGMRES();
      d.A_inv->SetKDim(200);
      d.A_inv->SetOperator(*d.AE);
      d.A_inv->SetPreconditioner(*d.A_prec);
      d.A_inv->SetRelTol(rel_tol);
      d.A_inv->SetAbsTol(abs_tol);
      d.A_inv->SetMaxIter(max_iter);
      d.A_inv->SetPrintLevel(print_level);
      d.A_inv->iterative_mode = false;
      Operator *EAinv = new ProductOperator(d.E.Ptr(), d.A_inv.get(),
                                            false, false);
      if (method == Method::INTERPOLATION)
      {
         B_t.Reset(EAinv);
      }
      else
      {
         B_t.Reset(new ProductOperator(EAinv, d.M.Ptr(), true, false));
      }
      return *B_t;
   }

   // General F with full column rank: B = (F^t M F)^{-1} F^t M with CG.
   d.S_inv = d.NewCG();
   // The assembled interpolation normal matrix Pi^t M Pi. It is S for
   // INTERPOLATION and its diagonal preconditions S for L2_PROJECTION, which
   // approximates the same transfer.
   bool linear = true;
   for (int p = 0; p < d.lo.eval->GetNP(); p++)
   {
      for (int k = 0; k < d.lo.eval->Dimension(); k++)
      {
         linear = linear && d.lo.eval->GetKnotVector(p, k).GetOrder() == 1;
      }
   }
   if (linear)
   {
      BuildInterpolation();
#ifdef MFEM_USE_MPI
      if (d.ho.Parallel())
      {
         d.S_I.Reset(RAP(d.M.As<HypreParMatrix>(), d.Pi.As<HypreParMatrix>()));
      }
      else
#endif
      {
         const SparseMatrix &Pi = *d.Pi.As<SparseMatrix>();
         d.S_I.Reset(RAP(Pi, *d.M.As<SparseMatrix>(), Pi));
      }
      d.S_prec.reset(new FixedPreconditioner(d.NewJacobi(*d.S_I).release()));
      d.S_inv->SetPreconditioner(*d.S_prec);
   }
   if (method == Method::INTERPOLATION)
   {
      d.S.Reset(d.S_I.Ptr(), false);
   }
   else
   {
      d.S.Reset(new NormalOperator(Ft, *d.M));
   }
   d.S_inv->SetOperator(*d.S);
   d.S_inv->SetRelTol(rel_tol);
   d.S_inv->SetAbsTol(abs_tol);
   d.S_inv->SetMaxIter(max_iter);
   d.S_inv->SetPrintLevel(print_level);
   d.S_inv->iterative_mode = false;
   B_t.Reset(new LeftInverseOperator(Ft, *d.M, *d.S_inv));
   return *B_t;
}

static Operator *MakeLocalDofOperator(FiniteElementSpace &fes_in,
                                      FiniteElementSpace &fes_out,
                                      const Operator &t_oper)
{
   const Operator *R = fes_in.GetRestrictionOperator();
   const Operator *P = fes_out.GetProlongationMatrix();
   if (!R && !P) { return nullptr; }
   if (!R) { R = new IdentityOperator(fes_in.GetVSize()); }
   if (!P) { P = new IdentityOperator(fes_out.GetVSize()); }
   return new TripleProductOperator(P, &t_oper, R,
                                    !fes_out.GetProlongationMatrix(), false,
                                    !fes_in.GetRestrictionOperator());
}

const Operator &NURBSGridTransfer::ForwardOperator()
{
   if (F.Ptr()) { return *F; }
   const Operator &Ft = TrueForwardOperator();
   Operator *op = MakeLocalDofOperator(dom_fes, ran_fes, Ft);
   if (op) { F.Reset(op); }
   else { F.Reset(const_cast<Operator*>(&Ft), false); }
   return *F;
}

const Operator &NURBSGridTransfer::BackwardOperator()
{
   if (B.Ptr()) { return *B; }
   const Operator &Bt = TrueBackwardOperator();
   Operator *op = MakeLocalDofOperator(ran_fes, dom_fes, Bt);
   if (op) { B.Reset(op); }
   else { B.Reset(const_cast<Operator*>(&Bt), false); }
   return *B;
}

void GetGlobalNURBSWeights(const FiniteElementSpace &fes, Vector &gweights)
{
   NURBSSpaceInfo info;
   info.Init(fes);
   gweights = info.eval->GetWeights();
}

void GetGlobalNURBSValues(const GridFunction &gf, Vector &gvals)
{
   const FiniteElementSpace &fes = *gf.FESpace();
   const NURBSExtension *ext = fes.GetNURBSext();
   MFEM_VERIFY(ext, "Not a NURBS space.");
   const int vdim = fes.GetVDim(), ntdof = ext->GetNTotalDof();
   gvals.SetSize(ntdof*vdim);
   gvals = 0.0;
#ifdef MFEM_USE_MPI
   const ParFiniteElementSpace *pfes =
      dynamic_cast<const ParFiniteElementSpace*>(&fes);
#endif
   for (int g = 0; g < ntdof; g++)
   {
      const int a = ext->GetActiveDof(g);
      if (a <= 0) { continue; }
      for (int c = 0; c < vdim; c++)
      {
         const int vl = fes.DofToVDof(a - 1, c);
#ifdef MFEM_USE_MPI
         // Only the owner contributes.
         if (pfes && pfes->GetLocalTDofNumber(vl) < 0) { continue; }
#endif
         gvals(g*vdim + c) = gf(vl);
      }
   }
#ifdef MFEM_USE_MPI
   if (pfes)
   {
      MPI_Allreduce(MPI_IN_PLACE, gvals.GetData(), gvals.Size(),
                    MPITypeMap<real_t>::mpi_type, MPI_SUM, pfes->GetComm());
   }
#endif
}

} // namespace mfem
