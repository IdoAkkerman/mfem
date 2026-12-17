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

#include "mfem.hpp"
#include "unit_tests.hpp"
#include "linalg/dtensor.hpp"

#include <cmath>

using namespace mfem;


TEST_CASE("BandMatrix", "[BandMatrix]")
{
   int size = GENERATE(4,6,8);
   int bandwidth =GENERATE(0,1,2);

   DenseMatrix dm(size,size);
   dm = 0.0;

   for (int i = 0; i < dm.Height(); i++)
   {
      for (int j  = std::max(i - bandwidth,0) ;
           j <= std::min(i + bandwidth, size-1) ; j++)
      {
         dm(i,j) = 10*(i+1) + (j+1);
      }
   }
   BandMatrix bm(dm);

   SECTION("DenseMatrix Constructor")
   {
      DenseMatrix diff(size);
      Add(dm,  bm, -1.0,diff);
      REQUIRE(diff.FNorm() == MFEM_Approx(0.0));
      Add(bm,  dm, -1.0, diff);
      REQUIRE(diff.FNorm() == MFEM_Approx(0.0));
   }

   SECTION("ToDenseMatrix")
   {
      DenseMatrix diff(size);
      DenseMatrix dm2 = bm.ToDenseMatrix();
      Add(bm, dm2, -1.0, diff);
      REQUIRE(diff.FNorm() == MFEM_Approx(0.0));
   }

   SECTION("Mult")
   {
      Vector x(size);
      for (int i = 0; i < dm.Height(); i++)
      {
         x[i] = i+1;
      }

      Vector bd(size), bb(size);
      bm.Mult(x, bb);
      dm.Mult(x, bd);

      Vector diff(size);
      add(bd, -1.0, bb, diff);

      REQUIRE(diff.Norml2() == MFEM_Approx(0.0));
   }

   MatrixInverse *idm = dm.Inverse();
   MatrixInverse *ibm = bm.Inverse();

   SECTION("Det")
   {
      REQUIRE(ibm->Det() == MFEM_Approx(dm.Det(), 1e-6, 1e-6));
      REQUIRE(ibm->Det() == MFEM_Approx(idm->Det(), 1e-6, 1e-6));
   }

   SECTION("Solve")
   {
      Vector x(size);
      for (int i = 0; i < dm.Height(); i++)
      {
         x[i] = i+1;
      }

      Vector bd(size), bb(size);
      ibm->Mult(x, bb);
      idm->Mult(x, bd);

      Vector diff(size);
      add(bd, -1.0, bb, diff);

      REQUIRE(diff.Norml2() == MFEM_Approx(0.0, 1e-6, 1e-6));
   }
   delete ibm;
   delete idm;

   SECTION("Invert")
   {
      BandMatrix inv = bm;
      inv.Invert();
      DenseMatrix ans(size);
      Mult(inv, bm, ans);
      ans -= DenseMatrix::Identity(size);
      REQUIRE(ans.FNorm() == MFEM_Approx(0.0, 1e-6, 1e-6));
   }
}

TEST_CASE("Approximate inverse of BandMatrix", "[BandMatrix]")
{
   int size = 16;
   int bandwidth = GENERATE(1,2,4);
   int power = GENERATE(2,4);
   Vector val(2*bandwidth + 1);
   for (int i = 0; i < bandwidth +1; i++)
   {
      val[i] = val[2*bandwidth - i] = pow(i+1, power);
   }

   DenseMatrix dm(size,size);
   for (int i = 0; i < dm.Height(); i++)
   {
      for (int j  = std::max(i - bandwidth,0) ;
           j <= std::min(i + bandwidth, size-1) ; j++)
      {
         dm(i,j) = val[i - j + bandwidth];
      }
   }
   BandMatrix bm(dm);

   SECTION("DenseMatrix Constructor")
   {
      DenseMatrix diff(size);
      Add(dm,  bm, -1.0,diff);
      REQUIRE(diff.FNorm() == MFEM_Approx(0.0));
      Add(bm,  dm, -1.0, diff);
      REQUIRE(diff.FNorm() == MFEM_Approx(0.0));
   }


   SECTION("Approx Inverse -- reduce bandwidth of inverse")
   {
      mfem::out<<"-------------------------------------"<<std::endl;
      DenseMatrix I = DenseMatrix::Identity(size);
      DenseMatrix ans(size);

      real_t tol = 0.1;
      int steps  = 4;
      real_t fac = 10;
      mfem::out<<"Approximate inverse of band matrix"<<std::endl;
      mfem::out<<"req.tol --> bandwidth/bandwidth & achieved tol"<<std::endl;
      for (int i = 0; i < steps; i++, tol/=fac)
      {
         BandMatrix ainv(bm);

         ainv.Invert(tol);
         mfem::Mult(ainv, bm, ans);
         DenseMatrix diff(size);
         Add(ans, I, -1.0, diff);
         mfem::out<<std::setw(8)<<tol
                  <<" --> "<<std::setw(3)<<ainv.GetBandWidth()
                  <<"/"<<std::setw(3)<<bandwidth
                  <<" : "<<diff.FNorm()<<std::endl;
         REQUIRE(diff.FNorm() <tol);
      }
   }


   SECTION("Approx Inverse -- reduce bandwidth of input")
   {
      DenseMatrix ans(size);

      real_t tol = 0.1;
      int steps  = 4;
      real_t fac = 10;
      mfem::out<<"Inverse of approx band matrix"<<std::endl;
      mfem::out<<"req.tol --> bandwidth/bandwidth & achieved tol"<<std::endl;
      for (int i = 0; i < steps; i++, tol/=fac)
      {
         int bw_used;
         MatrixInverse *ainv = bm.Inverse(tol, bw_used);
         real_t inv_err = bm.TestInverse(ainv);

         mfem::out<<std::setw(8)<<tol
                  <<" --> "<<std::setw(3)<<bw_used
                  <<"/"<<std::setw(3)<<bandwidth
                  <<" : "<<inv_err<<std::endl;
         REQUIRE(inv_err <tol);
         delete ainv;
      }
   }
}

#ifdef MFEM_USE_LAPACK

/// Build the symmetric tridiagonal 1D Laplacian of size n (bandwidth 1).
/// Analytic eigenvalues: 2 - 2*cos(k*pi/(n+1)), k = 1..n.
static void BuildLaplacian1D(int n, DenseMatrix &K)
{
   K.SetSize(n, n);
   K = 0.0;
   for (int i = 0; i < n; i++)
   {
      K(i, i) = 2.0;
      if (i > 0)     { K(i, i-1) = -1.0; }
      if (i < n - 1) { K(i, i+1) = -1.0; }
   }
}

TEST_CASE("DenseMatrixGenEigensystem", "[BandMatrix]")
{
   int n = GENERATE(4, 6, 8);

   DenseMatrix K(n), M(n);
   BuildLaplacian1D(n, K);
   M = DenseMatrix::Identity(n);

   DenseMatrixGenEigensystem eig(K, M);
   eig.Eval();

   const Vector    &lambda = eig.Eigenvalues();
   const DenseMatrix &U    = eig.Eigenvectors();

   SECTION("Eigenvalues match analytic values")
   {
      for (int k = 0; k < n; k++)
      {
         real_t analytic = 2.0 - 2.0 * cos((k + 1) * M_PI / (n + 1));
         REQUIRE(lambda[k] == MFEM_Approx(analytic));
      }
   }

   SECTION("M-orthonormality: U^T M U = I")
   {
      DenseMatrix UtU(n);
      MultAtB(U, U, UtU);
      UtU -= DenseMatrix::Identity(n);
      REQUIRE(UtU.FNorm() == MFEM_Approx(0.0, 1e-10, 1e-10));
   }

   SECTION("Reconstruction: U^T K U = diag(lambda)")
   {
      DenseMatrix KU(n), UtKU(n);
      Mult(K, U, KU);
      MultAtB(U, KU, UtKU);
      for (int k = 0; k < n; k++) { UtKU(k, k) -= lambda[k]; }
      REQUIRE(UtKU.FNorm() == MFEM_Approx(0.0, 1e-10, 1e-10));
   }
}

TEST_CASE("BandMatrixGenEigensystem", "[BandMatrix]")
{
   int n = GENERATE(4, 6, 8);

   DenseMatrix K_dense(n), M_dense(n);
   BuildLaplacian1D(n, K_dense);
   M_dense = DenseMatrix::Identity(n);

   BandMatrix K(K_dense, 1);
   BandMatrix M(M_dense, 0);

   BandMatrixGenEigensystem beig(K, M);
   beig.Eval();

   const Vector    &lambda = beig.Eigenvalues();
   const DenseMatrix &U    = beig.Eigenvectors();

   SECTION("Eigenvalues match analytic values")
   {
      for (int k = 0; k < n; k++)
      {
         real_t analytic = 2.0 - 2.0 * cos((k + 1) * M_PI / (n + 1));
         REQUIRE(lambda[k] == MFEM_Approx(analytic));
      }
   }

   SECTION("M-orthonormality: U^T M U = I")
   {
      DenseMatrix UtU(n);
      MultAtB(U, U, UtU);
      UtU -= DenseMatrix::Identity(n);
      REQUIRE(UtU.FNorm() == MFEM_Approx(0.0, 1e-10, 1e-10));
   }

   SECTION("Eigenvalues match DenseMatrixGenEigensystem")
   {
      DenseMatrixGenEigensystem deig(K_dense, M_dense);
      deig.Eval();
      const Vector &dlambda = deig.Eigenvalues();
      for (int k = 0; k < n; k++)
      {
         REQUIRE(lambda[k] == MFEM_Approx(dlambda[k]));
      }
   }
}

#endif // MFEM_USE_LAPACK
