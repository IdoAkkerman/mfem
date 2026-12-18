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

// Implementation of class matrix

#include "matrix.hpp"
#include <iostream>
#include <iomanip>


namespace mfem
{

// Apply op (or its transpose) to every fiber X(i,:,o) of the tensor x.
static void TensorMultDefault(const Matrix &A, bool transpose, int I, int O,
                              const Vector &x, Vector &y)
{
   const int N = transpose ? A.Height() : A.Width();
   const int M = transpose ? A.Width() : A.Height();
   MFEM_VERIFY(x.Size() == I*N*O, "Input vector has the wrong size.");
   MFEM_VERIFY(y.Size() == I*M*O, "Output vector has the wrong size.");

   const real_t *xp = x.HostRead();
   Vector x_fiber(N), y_fiber(M);
   Vector y_tmp(y.Size());
   real_t *yp = y_tmp.HostWrite();
   for (int o = 0; o < O; o++)
   {
      for (int i = 0; i < I; i++)
      {
         real_t *xf = x_fiber.HostWrite();
         for (int n = 0; n < N; n++) { xf[n] = xp[i + I*(n + N*o)]; }

         if (transpose) { A.MultTranspose(x_fiber, y_fiber); }
         else { A.Mult(x_fiber, y_fiber); }

         const real_t *yf = y_fiber.HostRead();
         for (int m = 0; m < M; m++) { yp[i + I*(m + M*o)] = yf[m]; }
      }
   }
   y = y_tmp;
}

void Matrix::TensorMult(int I, int O, const Vector &x, Vector &y) const
{
   TensorMultDefault(*this, false, I, O, x, y);
}

void Matrix::TensorMultTranspose(int I, int O, const Vector &x,
                                 Vector &y) const
{
   TensorMultDefault(*this, true, I, O, x, y);
}

void Matrix::Print (std::ostream & os, int width_) const
{
   using namespace std;
   // output flags = scientific + show sign
   os << setiosflags(ios::scientific | ios::showpos);
   for (int i = 0; i < height; i++)
   {
      os << "[row " << i << "]\n";
      for (int j = 0; j < width; j++)
      {
         os << Elem(i,j) << " ";
         if ( !((j+1) % width_) )
         {
            os << '\n';
         }
      }
      os << '\n';
   }
   os << '\n';
}

}
