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

/** @file solvers.hpp
    Nonlinear and linear solver helpers of the kdvns driver: Newton with the
    paper's per-equation stopping rule, counting GMRES, a preconditioner
    overflow guard (the latter two as in the cahnHilliard driver), and a
    block-diagonal BoomerAMG preconditioner per field. No physics. */

#ifndef KDVNS_SOLVERS_HPP
#define KDVNS_SOLVERS_HPP

#include "mfem.hpp"
#include <memory>
#include <vector>

namespace mfem
{
namespace kdvns
{

/** Preconditioner wrapper that stops overflow from reaching GMRES. If the
    global sum of squares of the input or the output of the wrapped
    preconditioner is not finite, the output is set to zero and the flag `bad`
    is raised (sticky until reset). */
class GuardedSolver : public Solver
{
   Solver &s;
   MPI_Comm comm;
public:
   mutable bool bad = false;
   mutable int hits = 0;
   GuardedSolver(Solver &s_, MPI_Comm comm_)
      : Solver(0, false), s(s_), comm(comm_) {}
   void SetOperator(const Operator &op) override
   {
      height = op.Height(); width = op.Width();
      if (!bad) { s.SetOperator(op); }
   }
   void Mult(const Vector &b, Vector &x) const override
   {
      double ss = bad ? 0.0 : b*b, gss_in = 0.0, gss_out = 0.0;
      MPI_Allreduce(&ss, &gss_in, 1, MPI_DOUBLE, MPI_SUM, comm);
      if (!bad && IsFinite(gss_in))
      {
         s.Mult(b, x);
         ss = x*x;
         MPI_Allreduce(&ss, &gss_out, 1, MPI_DOUBLE, MPI_SUM, comm);
      }
      if (bad || !IsFinite(gss_in) || !IsFinite(gss_out))
      {
         if (!bad) { hits++; }
         bad = true;
         x = 0.0;
      }
   }
};

/// GMRES that accumulates its iteration count.
class CountingGMRES : public GMRESSolver
{
public:
   mutable long its = 0;
   mutable int fails = 0;
   const GuardedSolver *guard = nullptr;
   CountingGMRES(MPI_Comm comm) : GMRESSolver(comm) {}
   void Mult(const Vector &b, Vector &x) const override
   {
      if (guard && guard->bad) { x = 0.0; fails++; return; }
      GMRESSolver::Mult(b, x);
      if (guard && guard->bad) { x = 0.0; }
      its += GetNumIterations();
      if (!GetConverged()) { fails++; }
   }
};

/** Block preconditioner with one BoomerAMG per field. The operator is a
    HypreParMatrix on a space with @a nf fields ordered by nodes, so that the
    true dofs of each rank are [field 0 | field 1 | ...] in equal parts.
    Modes: 0 block diagonal (Jacobi); 1 block lower Gauss-Seidel (fields in
    the order rho, u_1, ..., using the coupling blocks A(f,g), g < f);
    2 block upper Gauss-Seidel (reverse order); 3 symmetric (1 then 2). */
class BlockAMG : public Solver
{
   int nf, mode;
   Array2D<HypreParMatrix*> blocks;
   std::vector<std::unique_ptr<HypreBoomerAMG>> amg;
   mutable Vector bb, xb, r, t;
   /// One block sweep: x_f = AMG_f (b_f - sum_{g != f, g in done} A(f,g) x_g)
   void Sweep(const Vector &b, Vector &x, bool forward,
              std::vector<bool> &done) const
   {
      const int n = b.Size()/nf;
      r.SetSize(n); t.SetSize(n);
      for (int k = 0; k < nf; k++)
      {
         const int f = forward ? k : nf - 1 - k;
         bb.MakeRef(const_cast<Vector&>(b), f*n, n);
         r = bb;
         for (int g = 0; g < nf; g++)
         {
            if (g == f || !done[g]) { continue; }
            xb.MakeRef(x, g*n, n);
            blocks(f, g)->Mult(xb, t);
            r -= t;
         }
         xb.MakeRef(x, f*n, n);
         amg[f]->Mult(r, xb);
         done[f] = true;
      }
   }
public:
   BlockAMG(int nf_, int mode_ = 0) : Solver(0, false), nf(nf_), mode(mode_) {}
   ~BlockAMG() { Clear(); }
   void Clear()
   {
      amg.clear();
      for (int i = 0; i < blocks.NumRows(); i++)
         for (int j = 0; j < blocks.NumCols(); j++) { delete blocks(i, j); }
      blocks.SetSize(0, 0);
   }
   void SetOperator(const Operator &op) override
   {
      const HypreParMatrix *A = dynamic_cast<const HypreParMatrix*>(&op);
      MFEM_VERIFY(A, "BlockAMG needs a HypreParMatrix");
      height = op.Height(); width = op.Width();
      Clear();
      blocks.SetSize(nf, nf);
      A->GetBlocks(blocks);
      for (int f = 0; f < nf; f++)
      {
         amg.emplace_back(new HypreBoomerAMG(*blocks(f, f)));
         amg.back()->SetPrintLevel(0);
      }
   }
   void Mult(const Vector &b, Vector &x) const override
   {
      std::vector<bool> done(nf, false);
      if (mode == 0)
      {
         const int n = b.Size()/nf;
         for (int f = 0; f < nf; f++)
         {
            bb.MakeRef(const_cast<Vector&>(b), f*n, n);
            xb.MakeRef(x, f*n, n);
            amg[f]->Mult(bb, xb);
         }
         return;
      }
      if (mode == 1 || mode == 3) { Sweep(b, x, true, done); }
      if (mode == 2) { Sweep(b, x, false, done); }
      if (mode == 3)
      {
         // backward sweep using all blocks (the forward result for g > f is
         // replaced in turn)
         const int n = b.Size()/nf;
         r.SetSize(n); t.SetSize(n);
         for (int f = nf - 2; f >= 0; f--)
         {
            bb.MakeRef(const_cast<Vector&>(b), f*n, n);
            r = bb;
            for (int g = 0; g < nf; g++)
            {
               if (g == f) { continue; }
               xb.MakeRef(x, g*n, n);
               blocks(f, g)->Mult(xb, t);
               r -= t;
            }
            xb.MakeRef(x, f*n, n);
            amg[f]->Mult(r, xb);
         }
      }
   }
};

/** Newton's method with the stopping rule of the paper (Section 3.3.1): the
    continuity residual R^C (field 0) and the momentum residual R^M (fields
    1..nf-1) must both be reduced to rel_tol of their initial values,
    separately. A block whose initial residual is (nearly) zero, e.g. R^C at
    the first step with u = 0, is measured against floor*||R_0|| instead
    (tolerance rel_tol*max(||R_b,0||, floor*||R_0||)). Also stops (as not
    converged) a solve whose residual grows by more than div_factor, is not
    finite, or whose preconditioner overflowed. The unknown is ordered by
    nodes: the true dofs of each rank are [field 0 | field 1 | ...]. */
class BlockNewton : public NewtonSolver
{
public:
   int nf;
   real_t floor = 1e-3;
   real_t div_factor = 1e4;
   GuardedSolver *guard = nullptr;
   mutable long calls = 0, its = 0;
   mutable int fails = 0, diverged = 0;

   BlockNewton(MPI_Comm comm, int nf_) : NewtonSolver(comm), nf(nf_) {}

   /// Global norms of the continuity and momentum parts of @a v.
   void BlockNorms(const Vector &v, real_t &nc, real_t &nm) const
   {
      const int n = v.Size()/nf;
      const real_t *d = v.HostRead();   // device runs: read on the host
      double loc[2] = {0.0, 0.0}, glob[2];
      for (int i = 0; i < n; i++) { loc[0] += d[i]*d[i]; }
      for (int i = n; i < v.Size(); i++) { loc[1] += d[i]*d[i]; }
      MPI_Allreduce(loc, glob, 2, MPI_DOUBLE, MPI_SUM, GetComm());
      nc = sqrt(glob[0]); nm = sqrt(glob[1]);
   }

   void Mult(const Vector &b, Vector &x) const override
   {
      MFEM_VERIFY(iterative_mode, "BlockNewton needs iterative_mode = true");
      if (guard) { guard->bad = false; }
      r.SetSize(x.Size());
      c.SetSize(x.Size());
      oper->Mult(x, r);
      if (b.Size() == r.Size()) { r -= b; }
      real_t nc, nm;
      BlockNorms(r, nc, nm);
      const real_t n0 = std::hypot(nc, nm);
      initial_norm = n0;
      const real_t tolc = std::max(rel_tol*std::max(nc, floor*n0), abs_tol);
      const real_t tolm = std::max(rel_tol*std::max(nm, floor*n0), abs_tol);
      converged = false;
      int it = 0;
      for (;; it++)
      {
         const real_t nrm = std::hypot(nc, nm);
         if (print_options.iterations && GetRank() == 0)
         {
            mfem::out << "   Newton " << it << ": |R^C| = " << nc << " (tol "
                      << tolc << "), |R^M| = " << nm << " (tol " << tolm
                      << ")\n";
         }
         if (nc <= tolc && nm <= tolm) { converged = true; break; }
         if (it >= max_iter) { break; }
         if (!IsFinite(nrm) || (div_factor > 0.0 && nrm > div_factor*n0) ||
             (guard && guard->bad))
         {
            diverged++;
            break;
         }
         grad = &oper->GetGradient(x);
         prec->SetOperator(*grad);
         prec->Mult(r, c);
         if (guard && guard->bad) { diverged++; break; }
         x -= c;
         oper->Mult(x, r);
         if (b.Size() == r.Size()) { r -= b; }
         BlockNorms(r, nc, nm);
      }
      final_iter = it;
      final_norm = std::hypot(nc, nm);
      calls++;
      its += it;
      if (!converged) { fails++; }
   }

   int GetRank() const { int r; MPI_Comm_rank(GetComm(), &r); return r; }
};

} // namespace kdvns
} // namespace mfem

#endif
