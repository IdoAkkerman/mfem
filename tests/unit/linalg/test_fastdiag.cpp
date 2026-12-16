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

#include <cmath>

using namespace mfem;

namespace fastdiag_test
{

// Symmetric tridiagonal (Toeplitz) matrix: d on the diagonal, o next to it.
DenseMatrix Tridiag(int n, real_t d, real_t o)
{
   DenseMatrix A(n);
   A = 0.0;
   for (int i = 0; i < n; i++)
   {
      A(i, i) = d;
      if (i > 0)     { A(i, i-1) = o; }
      if (i < n - 1) { A(i, i+1) = o; }
   }
   return A;
}

// Dense S = alpha * My (x) Kx + beta * Ky (x) Mx, with the x index fastest:
// row/column index of (ix, iy) is ix + iy*nx.
DenseMatrix KroneckerSum(const DenseMatrix &Kx, const DenseMatrix &Mx,
                         const DenseMatrix &Ky, const DenseMatrix &My,
                         real_t alpha, real_t beta)
{
   const int nx = Kx.Height(), ny = Ky.Height(), N = nx*ny;
   DenseMatrix S(N);
   for (int iy = 0; iy < ny; iy++)
      for (int jy = 0; jy < ny; jy++)
         for (int ix = 0; ix < nx; ix++)
            for (int jx = 0; jx < nx; jx++)
            {
               S(ix + iy*nx, jx + jy*nx) =
                  alpha*My(iy, jy)*Kx(ix, jx) + beta*Ky(iy, jy)*Mx(ix, jx);
            }
   return S;
}

// Identity mapping: interior block is the whole vector.
Array<int> IdentityMap(int N)
{
   Array<int> map(N);
   for (int k = 0; k < N; k++) { map[k] = k; }
   return map;
}

// Interior (nx x ny) block embedded in an (nx+2) x (ny+2) grid with a one-DOF
// boundary layer on every side, both in lexicographic order.
Array<int> InteriorMap(int nx, int ny)
{
   const int gx = nx + 2;
   Array<int> map(nx*ny);
   for (int iy = 0; iy < ny; iy++)
      for (int ix = 0; ix < nx; ix++)
      {
         map[ix + iy*nx] = (ix + 1) + (iy + 1)*gx;
      }
   return map;
}

// Relative residual ||S x - b||_inf / ||b||_inf
real_t RelResidual(const DenseMatrix &S, const Vector &x, const Vector &b)
{
   Vector r(b.Size());
   S.Mult(x, r);
   r -= b;
   return r.Normlinf() / b.Normlinf();
}

} // namespace fastdiag_test

using namespace fastdiag_test;

// ---------------------------------------------------------------------------
// Works without LAPACK: the eigendecomposition of the 1D finite-difference
// Laplacian tridiag(-1, 2, -1) with M = I is known in closed form,
//    q_k(i) = sqrt(2/(n+1)) sin(i k pi/(n+1)),  lambda_k = 2 - 2 cos(k pi/(n+1)),
// so the Q/lambda constructor can be tested on its own.
// ---------------------------------------------------------------------------
TEST_CASE("FastDiag: analytic eigenvectors", "[FastDiag]")
{
   const int nx = 6, ny = 4, N = nx*ny;
   const real_t alpha = 1.0, beta = 1.0;

   auto sine_basis = [](int n, DenseMatrix &Q, Vector &lam)
   {
      Q.SetSize(n);
      lam.SetSize(n);
      const real_t h = M_PI / (n + 1);
      for (int k = 0; k < n; k++)
      {
         lam(k) = 2.0 - 2.0*std::cos((k + 1)*h);
         for (int i = 0; i < n; i++)
         {
            Q(i, k) = std::sqrt(2.0/(n + 1)) * std::sin((i + 1)*(k + 1)*h);
         }
      }
   };

   DenseMatrix Qx, Qy;
   Vector lx, ly;
   sine_basis(nx, Qx, lx);
   sine_basis(ny, Qy, ly);

   DenseMatrix Kx = Tridiag(nx, 2.0, -1.0), Ky = Tridiag(ny, 2.0, -1.0);
   DenseMatrix Ix(nx), Iy(ny);
   Ix = 0.0; Iy = 0.0;
   for (int i = 0; i < nx; i++) { Ix(i, i) = 1.0; }
   for (int i = 0; i < ny; i++) { Iy(i, i) = 1.0; }

   DenseMatrix S = KroneckerSum(Kx, Ix, Ky, Iy, alpha, beta);
   FastDiagonalizationSolver fd(Qx, lx, Qy, ly, alpha, beta,
                                IdentityMap(N), N);

   Vector b(N), x(N);
   b.Randomize(1);
   fd.Mult(b, x);

   REQUIRE(RelResidual(S, x, b) < 1e-12);
}

#ifdef MFEM_USE_LAPACK

TEST_CASE("FastDiag: generalized eigensolver", "[FastDiag]")
{
   // Linear-FEM-like stiffness and mass matrices (both SPD)
   const int n = 7;
   DenseMatrix K = Tridiag(n, 2.0, -1.0), M = Tridiag(n, 4.0/6, 1.0/6);

   DenseMatrix Q;
   Vector lam;
   DenseMatrix Kc(K), Mc(M);
   Kc.Eigensystem(Mc, lam, Q);

   REQUIRE(Q.Height() == n);
   REQUIRE(lam.Size() == n);

   SECTION("Eigenvectors are M-orthonormal: Q^T M Q = I")
   {
      DenseMatrix MQ(n), QtMQ(n);
      Mult(M, Q, MQ);
      MultAtB(Q, MQ, QtMQ);
      for (int i = 0; i < n; i++)
         for (int j = 0; j < n; j++)
         {
            REQUIRE(QtMQ(i, j) == MFEM_Approx(i == j ? 1.0 : 0.0));
         }
   }

   SECTION("K Q = M Q Lambda, with positive eigenvalues")
   {
      DenseMatrix KQ(n), MQ(n);
      Mult(K, Q, KQ);
      Mult(M, Q, MQ);
      for (int j = 0; j < n; j++)
      {
         REQUIRE(lam(j) > 0.0);
         for (int i = 0; i < n; i++)
         {
            REQUIRE(KQ(i, j) == MFEM_Approx(lam(j)*MQ(i, j)));
         }
      }
   }
}

TEST_CASE("FastDiag: exact inverse of a generalized Kronecker sum",
          "[FastDiag]")
{
   // Different sizes and alpha != beta, so a swapped xi/eta direction or a
   // swapped alpha/beta makes this test fail.
   const int nx = 5, ny = 3, N = nx*ny;
   const real_t alpha = 0.7, beta = 1.3;

   DenseMatrix Kx = Tridiag(nx, 2.0, -1.0), Mx = Tridiag(nx, 4.0/6, 1.0/6);
   DenseMatrix Ky = Tridiag(ny, 3.0, -1.0), My = Tridiag(ny, 4.0/6, 1.0/6);
   DenseMatrix S = KroneckerSum(Kx, Mx, Ky, My, alpha, beta);

   FastDiagonalizationSolver fd(Kx, Mx, Ky, My, alpha, beta,
                                IdentityMap(N), N);

   Vector b(N), x(N);
   b.Randomize(2);

   SECTION("S * FD(b) = b")
   {
      fd.Mult(b, x);
      REQUIRE(RelResidual(S, x, b) < 1e-10);
   }

   SECTION("FD(S * u) = u")
   {
      Vector u(N), Su(N);
      u.Randomize(3);
      S.Mult(u, Su);
      fd.Mult(Su, x);
      x -= u;
      REQUIRE(x.Normlinf() < 1e-10 * u.Normlinf());
   }

   SECTION("Both constructors give the same result")
   {
      DenseMatrix Qx, Qy;
      Vector lx, ly;
      DenseMatrix Kxc(Kx), Mxc(Mx), Kyc(Ky), Myc(My);
      Kxc.Eigensystem(Mxc, lx, Qx);
      Kyc.Eigensystem(Myc, ly, Qy);

      FastDiagonalizationSolver fd2(Qx, lx, Qy, ly, alpha, beta,
                                    IdentityMap(N), N);
      Vector x2(N);
      fd.Mult(b, x);
      fd2.Mult(b, x2);
      x2 -= x;
      REQUIRE(x2.Normlinf() < 1e-12 * x.Normlinf());
   }
}

TEST_CASE("FastDiag: preconditioner is symmetric positive definite",
          "[FastDiag]")
{
   const int nx = 4, ny = 6, N = nx*ny;
   const real_t alpha = 2.0, beta = 0.5;

   DenseMatrix Kx = Tridiag(nx, 2.0, -1.0), Mx = Tridiag(nx, 4.0/6, 1.0/6);
   DenseMatrix Ky = Tridiag(ny, 2.0, -1.0), My = Tridiag(ny, 4.0/6, 1.0/6);
   FastDiagonalizationSolver fd(Kx, Mx, Ky, My, alpha, beta,
                                IdentityMap(N), N);

   Vector u(N), v(N), Pu(N), Pv(N);
   u.Randomize(4);
   v.Randomize(5);
   fd.Mult(u, Pu);
   fd.Mult(v, Pv);

   // (u, P v) == (P u, v), required by PCG
   REQUIRE((u * Pv) == MFEM_Approx(Pu * v));
   // (u, P u) > 0
   REQUIRE((u * Pu) > 0.0);
}

TEST_CASE("FastDiag: boundary DOFs are passed through", "[FastDiag]")
{
   // Interior block (nx x ny) inside a grid with a boundary layer, like a
   // single patch with Dirichlet conditions on all sides.
   const int nx = 4, ny = 3;
   const int gx = nx + 2, gy = ny + 2, Nfull = gx*gy;
   const real_t alpha = 1.1, beta = 0.9;

   DenseMatrix Kx = Tridiag(nx, 2.0, -1.0), Mx = Tridiag(nx, 4.0/6, 1.0/6);
   DenseMatrix Ky = Tridiag(ny, 2.0, -1.0), My = Tridiag(ny, 4.0/6, 1.0/6);
   DenseMatrix S = KroneckerSum(Kx, Mx, Ky, My, alpha, beta);

   Array<int> map = InteriorMap(nx, ny);
   FastDiagonalizationSolver fd(Kx, Mx, Ky, My, alpha, beta, map, Nfull);

   Vector b(Nfull), x(Nfull);
   b.Randomize(6);
   fd.Mult(b, x);

   // Mark interior DOFs
   Array<bool> interior(Nfull);
   interior = false;
   for (int k = 0; k < map.Size(); k++) { interior[map[k]] = true; }

   SECTION("Boundary entries are unchanged (identity)")
   {
      for (int i = 0; i < Nfull; i++)
      {
         if (!interior[i]) { REQUIRE(x(i) == b(i)); }
      }
   }

   SECTION("Interior entries solve the Kronecker system")
   {
      Vector b_int(nx*ny), x_int(nx*ny);
      for (int k = 0; k < nx*ny; k++)
      {
         b_int(k) = b(map[k]);
         x_int(k) = x(map[k]);
      }
      REQUIRE(RelResidual(S, x_int, b_int) < 1e-10);
   }
}

TEST_CASE("FastDiag: PCG with exact FD preconditioner", "[FastDiag]")
{
   // Affine case: FD is the exact inverse, so PCG should converge in one
   // iteration (Research Question 1, on a small hand-built problem).
   const int nx = 8, ny = 5, N = nx*ny;
   const real_t alpha = 0.5, beta = 2.0;

   DenseMatrix Kx = Tridiag(nx, 2.0, -1.0), Mx = Tridiag(nx, 4.0/6, 1.0/6);
   DenseMatrix Ky = Tridiag(ny, 2.0, -1.0), My = Tridiag(ny, 4.0/6, 1.0/6);
   DenseMatrix S = KroneckerSum(Kx, Mx, Ky, My, alpha, beta);

   FastDiagonalizationSolver fd(Kx, Mx, Ky, My, alpha, beta,
                                IdentityMap(N), N);

   Vector b(N), x(N);
   b.Randomize(7);
   x = 0.0;

   CGSolver cg;
   cg.SetOperator(S);
   cg.SetPreconditioner(fd);
   cg.SetRelTol(1e-12);
   cg.SetAbsTol(0.0);
   cg.SetMaxIter(50);
   cg.SetPrintLevel(0);
   cg.Mult(b, x);

   REQUIRE(cg.GetConverged());
   REQUIRE(cg.GetNumIterations() <= 2);
   REQUIRE(RelResidual(S, x, b) < 1e-10);
}

#endif // MFEM_USE_LAPACK