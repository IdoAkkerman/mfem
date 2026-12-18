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

namespace
{

DenseMatrix RandomDenseMatrix(int h, int w, int seed)
{
   DenseMatrix A(h, w);
   Vector v(A.HostWrite(), h*w);
   v.Randomize(seed);
   v -= 0.5;
   return A;
}

BandMatrix RandomBandMatrix(int h, int w, int bw, int seed)
{
   const DenseMatrix R = RandomDenseMatrix(h, w, seed);
   BandMatrix B(h, w, bw);
   for (int i = 0; i < h; i++)
   {
      for (int j = std::max(0, i - bw); j <= std::min(w - 1, i + bw); j++)
      {
         B.Elem(i, j) = R(i, j);
      }
   }
   return B;
}

// Max norm of a - ref, relative to the max norm of ref.
real_t RelativeError(DenseMatrix &a, const DenseMatrix &ref)
{
   a.HostReadWrite();
   a -= ref;
   return a.MaxMaxNorm() / ref.MaxMaxNorm();
}

} // namespace

TEST_CASE("BandMatrix products", "[BandMatrix][GPU]")
{
   const real_t tol = 1e3 * std::numeric_limits<real_t>::epsilon();

   // Rectangular band matrices, and dense matrices of matching sizes.
   const BandMatrix B = RandomBandMatrix(7, 5, 2, 1);  // m x n
   const BandMatrix C = RandomBandMatrix(5, 6, 1, 2);  // n x p, for B C
   const BandMatrix E = RandomBandMatrix(4, 5, 1, 3);  // p x n, for B E^T
   const BandMatrix F = RandomBandMatrix(7, 3, 1, 4);  // m x p, for B^T F
   const DenseMatrix D_nk = RandomDenseMatrix(5, 3, 5);
   const DenseMatrix D_km = RandomDenseMatrix(3, 7, 6);
   const DenseMatrix D_kn = RandomDenseMatrix(3, 5, 7);
   const DenseMatrix D_mk = RandomDenseMatrix(7, 3, 8);
   const DenseMatrix Bd = B.ToDenseMatrix(), Cd = C.ToDenseMatrix();
   const DenseMatrix Ed = E.ToDenseMatrix(), Fd = F.ToDenseMatrix();

   // Each check computes the dense reference first, because the band product
   // may move the data of its arguments to the device.
   auto check = [&](int h, int w, auto ref_product, auto band_product)
   {
      DenseMatrix ref(h, w), a(h, w);
      ref_product(ref);
      band_product(a);
      REQUIRE(RelativeError(a, ref) <= tol);
   };

   SECTION("Mult")
   {
      check(7, 3, [&](DenseMatrix &r) { Mult(Bd, D_nk, r); },
      [&](DenseMatrix &a) { Mult(B, D_nk, a); });
      check(3, 5, [&](DenseMatrix &r) { Mult(D_km, Bd, r); },
      [&](DenseMatrix &a) { Mult(D_km, B, a); });
      check(7, 6, [&](DenseMatrix &r) { Mult(Bd, Cd, r); },
      [&](DenseMatrix &a) { Mult(B, C, a); });
   }

   SECTION("MultABt")
   {
      check(7, 3, [&](DenseMatrix &r) { MultABt(Bd, D_kn, r); },
      [&](DenseMatrix &a) { MultABt(B, D_kn, a); });
      check(3, 7, [&](DenseMatrix &r) { MultABt(D_kn, Bd, r); },
      [&](DenseMatrix &a) { MultABt(D_kn, B, a); });
      check(7, 4, [&](DenseMatrix &r) { MultABt(Bd, Ed, r); },
      [&](DenseMatrix &a) { MultABt(B, E, a); });
   }

   SECTION("MultAtB")
   {
      check(5, 3, [&](DenseMatrix &r) { MultAtB(Bd, D_mk, r); },
      [&](DenseMatrix &a) { MultAtB(B, D_mk, a); });
      check(3, 5, [&](DenseMatrix &r) { MultAtB(D_mk, Bd, r); },
      [&](DenseMatrix &a) { MultAtB(D_mk, B, a); });
      check(5, 3, [&](DenseMatrix &r) { MultAtB(Bd, Fd, r); },
      [&](DenseMatrix &a) { MultAtB(B, F, a); });
   }

   SECTION("Mult and MultTranspose with vectors")
   {
      Vector x(5), y(7), y_ref(7), z(7), w(5), w_ref(5);
      x.Randomize(9);
      z.Randomize(10);
      Bd.Mult(x, y_ref);
      Bd.MultTranspose(z, w_ref);
      B.Mult(x, y);
      B.MultTranspose(z, w);
      y -= y_ref;
      w -= w_ref;
      REQUIRE(y.Normlinf() <= tol * y_ref.Normlinf());
      REQUIRE(w.Normlinf() <= tol * w_ref.Normlinf());
   }
}
