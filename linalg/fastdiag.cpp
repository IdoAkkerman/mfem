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
   real_t alpha_, real_t beta_, const Array<int> &lex2glob_, int N)
   : Solver(N), alpha(alpha_), beta(beta_),
     Qx(Qx_), Qy(Qy_), lx(lx_), ly(ly_), lex2glob(lex2glob_)
{
   Init();
}

#ifdef MFEM_USE_LAPACK
FastDiagonalizationSolver::FastDiagonalizationSolver(
   DenseMatrix Kx, DenseMatrix Mx, DenseMatrix Ky, DenseMatrix My,
   real_t alpha_, real_t beta_, const Array<int> &lex2glob_, int N)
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
   MFEM_VERIFY(b.Size() == width && x.Size() == height,
               "Incompatible vector sizes in FastDiagonalizationSolver::Mult.");

   const int n_int = nx * ny;
   const real_t *b_ptr = b.HostRead();
   const int *l2g = lex2glob.HostRead();

   // 1. Gather interior block (column-major, so F's memory is vec(F))
   real_t *f_in = F.HostWrite();
   for (int k = 0; k < n_int; k++) { f_in[k] = b_ptr[l2g[k]]; }

   // 2. Transform: Y = Qx^T F Qy
   MultAtB(Qx, F, T);
   mfem::Mult(T, Qy, Y);

   // 3. Divide entrywise by alpha*lambda_i + beta*mu_j
   const real_t *lx_ptr = lx.HostRead();
   const real_t *ly_ptr = ly.HostRead();
   real_t *y_ptr = Y.HostReadWrite();
   for (int j = 0; j < ny; j++)
   {
      const real_t b_ly = beta * ly_ptr[j];
      for (int i = 0; i < nx; i++)
      {
         const real_t denom = alpha * lx_ptr[i] + b_ly;
         MFEM_VERIFY(denom != real_t(0),
                     "Zero eigenvalue denominator in FastDiagonalizationSolver.");
         y_ptr[i + j * nx] /= denom;
      }
   }

   // 4. Transform back: F = Qx Y Qy^T
   mfem::Mult(Qx, Y, T);
   mfem::MultABt(T, Qy, F);

   // 5. Copy essential DOFs (identity) and scatter interior block
   if (&x != &b && n_int < height)
   {
      x = b;
   }
   const real_t *f_out = F.HostRead();
   real_t *x_ptr = (n_int < height) ? x.HostReadWrite() : x.HostWrite();
   for (int k = 0; k < n_int; k++) { x_ptr[l2g[k]] = f_out[k]; }
}

} // namespace mfem
