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

#include "fastdiag.hpp"

namespace mfem
{

void FastDiagonalizationSolver::Init()
{
   MFEM_VERIFY(Qx.Height() == Qx.Width() && Qy.Height() == Qy.Width(),
               "Q matrices must be square.");
   nx = Qx.Height();
   ny = Qy.Height();
   MFEM_VERIFY(lx.Size() == nx && ly.Size() == ny,
               "Eigenvalue vectors have the wrong size.");
   MFEM_VERIFY(lex2glob.Size() == nx*ny,
               "lex2glob must have nx*ny entries.");
   F.SetSize(nx, ny);
   T.SetSize(nx, ny);
   Y.SetSize(nx, ny);
}

FastDiagonalizationSolver::FastDiagonalizationSolver(
   const DenseMatrix &Qx_, const Vector &lx_,
   const DenseMatrix &Qy_, const Vector &ly_,
   double alpha_, double beta_, const Array<int> &lex2glob_, int N)
   : Solver(N), alpha(alpha_), beta(beta_),
     Qx(Qx_), Qy(Qy_), lx(lx_), ly(ly_), lex2glob(lex2glob_)
{
   Init();
}

#ifdef MFEM_USE_LAPACK
FastDiagonalizationSolver::FastDiagonalizationSolver(
   DenseMatrix Kx, DenseMatrix Mx, DenseMatrix Ky, DenseMatrix My,
   double alpha_, double beta_, const Array<int> &lex2glob_, int N)
   : Solver(N), alpha(alpha_), beta(beta_), lex2glob(lex2glob_)
{
   // Solves K q = lambda M q with Q^T M Q = I (LAPACK dsygv)
   Kx.Eigensystem(Mx, lx, Qx);
   Ky.Eigensystem(My, ly, Qy);
   Init();
}
#endif

void FastDiagonalizationSolver::Mult(const Vector &b, Vector &x) const
{
   // 1. Essential DOFs: identity
   x = b;

   // 2. Gather interior block (column-major, so F's memory is vec(F))
   double *f = F.GetData();
   for (int k = 0; k < nx*ny; k++) { f[k] = b[lex2glob[k]]; }

   // 3. Transform: Y = Qx^T F Qy
   MultAtB(Qx, F, T);
   mfem::Mult(T, Qy, Y);

   // 4. Divide entrywise by alpha*lambda_i + beta*mu_j
   for (int j = 0; j < ny; j++)
   {
      for (int i = 0; i < nx; i++)
      {
         Y(i, j) /= alpha*lx(i) + beta*ly(j);
      }
   }

   // 5. Transform back: F = Qx Y Qy^T
   mfem::Mult(Qx, Y, T);
   mfem::MultABt(T, Qy, F);

   // 6. Scatter
   for (int k = 0; k < nx*ny; k++) { x[lex2glob[k]] = f[k]; }
}

} // namespace mfem
