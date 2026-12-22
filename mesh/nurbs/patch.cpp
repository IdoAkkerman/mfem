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

#include "patch.hpp"
#include "tensor.hpp"
#include "../../general/error.hpp"

namespace mfem
{

namespace nurbs
{

Patch *Patch::New(const std::vector<Knots> &knots)
{
   switch (knots.size())
   {
      case 1: return new Patch1D(knots);
      case 2: return new Patch2D(knots);
      case 3: return new Patch3D(knots);
   }
   MFEM_ABORT("Patch::New: invalid dimension " << knots.size());
   return nullptr;
}

int Patch::NumDofs() const
{
   int n = 1;
   for (const Knots &k : kv) { n *= k.NumBasis(); }
   return n;
}

void Patch::GetSizes(Array<int> &n) const
{
   n.SetSize(Dimension());
   for (int d = 0; d < Dimension(); d++) { n[d] = kv[d].NumBasis(); }
}

void Patch::ApplyKronecker(const Array<const SparseMatrix*> &A, int ncomp,
                           const Vector &x, Vector &y) const
{
   Array<int> n;
   GetSizes(n);
   nurbs::ApplyKronecker(A, n, ncomp, x, y);
}

Patch1D::Patch1D(const std::vector<Knots> &knots) : Patch(knots)
{
   MFEM_VERIFY(kv.size() == 1, "Patch1D needs one knot vector");
}

void Patch1D::Evaluate(const Vector &c, int ncomp, const real_t *u,
                       Vector &val) const
{
   const int n0 = kv[0].NumBasis(), p0 = kv[0].Degree();
   const int s0 = kv[0].FindSpan(u[0]);
   Vector N0;
   kv[0].EvalBasis(s0, u[0], N0);
   val.SetSize(ncomp);
   val = 0.0;
   for (int l = 0; l < ncomp; l++)
   {
      for (int a = 0; a <= p0; a++)
      {
         val(l) += N0(a)*c((s0 - p0 + a) + n0*l);
      }
   }
}

Patch2D::Patch2D(const std::vector<Knots> &knots) : Patch(knots)
{
   MFEM_VERIFY(kv.size() == 2, "Patch2D needs two knot vectors");
}

void Patch2D::Evaluate(const Vector &c, int ncomp, const real_t *u,
                       Vector &val) const
{
   const int n0 = kv[0].NumBasis(), p0 = kv[0].Degree();
   const int n1 = kv[1].NumBasis(), p1 = kv[1].Degree();
   const int s0 = kv[0].FindSpan(u[0]), s1 = kv[1].FindSpan(u[1]);
   Vector N0, N1;
   kv[0].EvalBasis(s0, u[0], N0);
   kv[1].EvalBasis(s1, u[1], N1);
   val.SetSize(ncomp);
   val = 0.0;
   for (int l = 0; l < ncomp; l++)
   {
      for (int b = 0; b <= p1; b++)
      {
         for (int a = 0; a <= p0; a++)
         {
            const int i = s0 - p0 + a, j = s1 - p1 + b;
            val(l) += N0(a)*N1(b)*c(i + n0*(j + n1*l));
         }
      }
   }
}

Patch3D::Patch3D(const std::vector<Knots> &knots) : Patch(knots)
{
   MFEM_VERIFY(kv.size() == 3, "Patch3D needs three knot vectors");
}

void Patch3D::Evaluate(const Vector &c, int ncomp, const real_t *u,
                       Vector &val) const
{
   const int n0 = kv[0].NumBasis(), p0 = kv[0].Degree();
   const int n1 = kv[1].NumBasis(), p1 = kv[1].Degree();
   const int n2 = kv[2].NumBasis(), p2 = kv[2].Degree();
   const int s0 = kv[0].FindSpan(u[0]), s1 = kv[1].FindSpan(u[1]);
   const int s2 = kv[2].FindSpan(u[2]);
   Vector N0, N1, N2;
   kv[0].EvalBasis(s0, u[0], N0);
   kv[1].EvalBasis(s1, u[1], N1);
   kv[2].EvalBasis(s2, u[2], N2);
   val.SetSize(ncomp);
   val = 0.0;
   for (int l = 0; l < ncomp; l++)
   {
      for (int g = 0; g <= p2; g++)
      {
         for (int b = 0; b <= p1; b++)
         {
            for (int a = 0; a <= p0; a++)
            {
               const int i = s0 - p0 + a, j = s1 - p1 + b, k = s2 - p2 + g;
               val(l) += N0(a)*N1(b)*N2(g)*c(i + n0*(j + n1*(k + n2*l)));
            }
         }
      }
   }
}

} // namespace nurbs

} // namespace mfem
