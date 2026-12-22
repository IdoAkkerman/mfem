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

#include "tensor.hpp"
#include "../../general/error.hpp"

namespace mfem
{

namespace nurbs
{

void ApplyAlongDirection(const SparseMatrix &A, int d, const Array<int> &n,
                         int ncomp, const Vector &x, Vector &y)
{
   MFEM_VERIFY(0 <= d && d < n.Size(), "invalid direction " << d);
   MFEM_VERIFY(A.Width() == n[d], "ApplyAlongDirection: operator width "
               << A.Width() << " != tensor size " << n[d]);
   int total = ncomp;
   for (int k = 0; k < n.Size(); k++) { total *= n[k]; }
   MFEM_VERIFY(x.Size() == total, "ApplyAlongDirection: invalid input size");

   // Sizes before and after direction d; the components are part of "after".
   int before = 1, after = ncomp;
   for (int k = 0; k < d; k++) { before *= n[k]; }
   for (int k = d + 1; k < n.Size(); k++) { after *= n[k]; }
   const int nd = n[d], m = A.Height();

   y.SetSize(before*m*after);
   y = 0.0;
   const int *I = A.GetI(), *J = A.GetJ();
   const real_t *V = A.GetData();
   for (int b = 0; b < after; b++)
   {
      for (int r = 0; r < m; r++)
      {
         for (int q = I[r]; q < I[r + 1]; q++)
         {
            const int k = J[q];
            const real_t a = V[q];
            const real_t *xk = x.GetData() + before*(k + nd*b);
            real_t *yr = y.GetData() + before*(r + m*b);
            for (int i = 0; i < before; i++) { yr[i] += a*xk[i]; }
         }
      }
   }
}

void ApplyKronecker(const Array<const SparseMatrix*> &A, const Array<int> &n,
                    int ncomp, const Vector &x, Vector &y)
{
   MFEM_VERIFY(A.Size() == n.Size(), "ApplyKronecker: one operator per "
               "direction is needed");
   Array<int> sizes(n);
   Vector tmp(x);
   for (int d = 0; d < n.Size(); d++)
   {
      if (A[d] == nullptr) { continue; }
      ApplyAlongDirection(*A[d], d, sizes, ncomp, tmp, y);
      sizes[d] = A[d]->Height();
      tmp = y;
   }
   y = tmp;
}

} // namespace nurbs

} // namespace mfem
