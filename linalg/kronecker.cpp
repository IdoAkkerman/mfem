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

#include "kronecker.hpp"
#include "../general/device.hpp"

#include <algorithm>
#include <climits>

namespace mfem
{

KroneckerProductOperator::KroneckerProductOperator(
   std::initializer_list<const Matrix *> factors_, const Array<bool> &own_)
   : factors(static_cast<int>(factors_.size()))
{
   int k = 0;
   for (const Matrix *A : factors_) { factors[k++] = A; }
   Init(own_);
}

KroneckerProductOperator::KroneckerProductOperator(
   const Array<const Matrix *> &factors_, const Array<bool> &own_)
{
   factors_.Copy(factors);
   Init(own_);
}

KroneckerProductOperator::~KroneckerProductOperator()
{
   for (int k = 0; k < factors.Size(); k++)
   {
      if (own[k]) { delete factors[k]; }
   }
}

void KroneckerProductOperator::Init(const Array<bool> &own_)
{
   const int d = factors.Size();
   MFEM_VERIFY(d > 0, "At least one factor is required.");
   MFEM_VERIFY(own_.Size() == 0 || own_.Size() == d,
               "The ownership array must be empty or have one entry per "
               "factor.");
   if (own_.Size() == 0)
   {
      own.SetSize(d);
      own = false;
   }
   else
   {
      own_.Copy(own);
   }

   height = width = 1;
   for (int k = 0; k < d; k++)
   {
      MFEM_VERIFY(factors[k] != nullptr, "Factor " << k << " is null.");
      const int h = factors[k]->Height(), w = factors[k]->Width();
      MFEM_VERIFY(h > 0 && w > 0, "Factor " << k << " is empty.");
      MFEM_VERIFY(height <= INT_MAX / h && width <= INT_MAX / w,
                  "The size of the Kronecker product overflows int.");
      height *= h;
      width *= w;
   }

   BuildSteps(false, mult_steps);
   BuildSteps(true, mult_transpose_steps);

#ifndef MFEM_THREAD_SAFE
   // Shrinking factors are applied first, so no intermediate vector is larger
   // than the input or the output.
   const int work_size = std::max(height, width);
   work1.UseDevice(true);
   work2.UseDevice(true);
   work1.SetSize(work_size);
   work2.SetSize(work_size);
#endif
}

void KroneckerProductOperator::BuildSteps(bool transpose,
                                          Array<Step> &steps) const
{
   const int d = factors.Size();
   Array<int> in_dim(d), out_dim(d), order(d);
   for (int k = 0; k < d; k++)
   {
      const int h = factors[k]->Height(), w = factors[k]->Width();
      in_dim[k] = transpose ? h : w;
      out_dim[k] = transpose ? w : h;
      order[k] = k;
   }

   // Apply the factors that shrink the vector most (relative to the cost of
   // applying them) first, and the factors that expand it last. When all
   // factors are square, this keeps the natural order 0, 1, ..., d-1.
   auto score = [&](int k)
   {
      const real_t cost = real_t(in_dim[k]) * real_t(out_dim[k]);
      return (real_t(in_dim[k]) - real_t(out_dim[k])) / cost;
   };
   std::stable_sort(order.begin(), order.end(),
   [&](int a, int b) { return score(a) > score(b); });

   // cur_dim[j] is the size in direction j of the tensor before each step.
   Array<int> cur_dim(in_dim);
   steps.SetSize(d);
   for (int s = 0; s < d; s++)
   {
      const int k = order[s];
      int I = 1, O = 1;
      for (int j = 0; j < k; j++) { I *= cur_dim[j]; }
      for (int j = k + 1; j < d; j++) { O *= cur_dim[j]; }
      steps[s] = {k, I, O};
      cur_dim[k] = out_dim[k];
   }
}

void KroneckerProductOperator::Apply(bool transpose, const Vector &x,
                                     Vector &y) const
{
   const int in_size = transpose ? height : width;
   const int out_size = transpose ? width : height;
   MFEM_VERIFY(x.Size() == in_size, "Input vector has the wrong size.");
   MFEM_VERIFY(y.Size() == out_size, "Output vector has the wrong size.");

#ifdef MFEM_THREAD_SAFE
   const int work_size = std::max(height, width);
   Vector work1, work2;
   work1.UseDevice(true);
   work2.UseDevice(true);
   work1.SetSize(work_size);
   work2.SetSize(work_size);
#endif

   const Array<Step> &steps = transpose ? mult_transpose_steps : mult_steps;
   const int d = steps.Size();

   // The steps alternate between the two work vectors. The first step reads
   // x and the last step writes y. With a single factor, x is copied first so
   // that x and y may be the same vector.
   Vector t_in, t_out;
   const Vector *src = &x;
   if (d == 1)
   {
      t_in.MakeRef(work2, 0, in_size);
      t_in = x;
      src = &t_in;
   }

   for (int s = 0; s < d; s++)
   {
      const Step &step = steps[s];
      const Matrix &A = *factors[step.k];
      const int out_dim = transpose ? A.Width() : A.Height();
      const int size = step.I * out_dim * step.O;

      Vector *dst = &y;
      if (s < d - 1)
      {
         t_out.MakeRef((s % 2 == 0) ? work1 : work2, 0, size);
         dst = &t_out;
      }

      if (transpose)
      {
         A.TensorMultTranspose(step.I, step.O, *src, *dst);
      }
      else
      {
         A.TensorMult(step.I, step.O, *src, *dst);
      }

      if (s < d - 1)
      {
         t_in.MakeRef(t_out, 0, size);
         src = &t_in;
      }
   }
}

void KroneckerProductOperator::Mult(const Vector &x, Vector &y) const
{
   Apply(false, x, y);
}

void KroneckerProductOperator::MultTranspose(const Vector &x, Vector &y) const
{
   Apply(true, x, y);
}

void KroneckerProductOperator::AssembleDiagonal(Vector &diag) const
{
   MFEM_VERIFY(height == width, "The operator is not square.");
   MFEM_VERIFY(diag.Size() == height, "The diagonal has the wrong size.");

   // Build diag = diag(A_{d-1}) (x) ... (x) diag(A_0), starting with the
   // slowest direction.
   real_t *dp = diag.HostWrite();
   dp[0] = 1.0;
   int size = 1;
   for (int k = factors.Size() - 1; k >= 0; k--)
   {
      const Matrix &A = *factors[k];
      MFEM_VERIFY(A.Height() == A.Width(), "Factor " << k << " is not square.");
      const int n = A.Height();
      // Go backwards, so that dp[j] is read before it is overwritten.
      for (int j = size - 1; j >= 0; j--)
      {
         const real_t v = dp[j];
         for (int i = n - 1; i >= 0; i--) { dp[i + n*j] = v * A.Elem(i, i); }
      }
      size *= n;
   }
}

MemoryClass KroneckerProductOperator::GetMemoryClass() const
{
   return Device::GetDeviceMemoryClass();
}

// Copy the nonzero entries of A into a new SparseMatrix.
static SparseMatrix *ToSparse(const Matrix &A)
{
   SparseMatrix *S = new SparseMatrix(A.Height(), A.Width());
   for (int i = 0; i < A.Height(); i++)
   {
      for (int j = 0; j < A.Width(); j++)
      {
         const real_t v = A.Elem(i, j);
         if (v != 0.0) { S->Set(i, j, v); }
      }
   }
   S->Finalize();
   return S;
}

// Return the Kronecker product A (x) B. Both matrices must be finalized.
static SparseMatrix *Kron(const SparseMatrix &A, const SparseMatrix &B)
{
   const int hb = B.Height(), wb = B.Width();
   SparseMatrix *C = new SparseMatrix(A.Height()*hb, A.Width()*wb);
   const int *Ai = A.HostReadI(), *Aj = A.HostReadJ();
   const int *Bi = B.HostReadI(), *Bj = B.HostReadJ();
   const real_t *Av = A.HostReadData(), *Bv = B.HostReadData();
   for (int ia = 0; ia < A.Height(); ia++)
   {
      for (int ib = 0; ib < hb; ib++)
      {
         for (int pa = Ai[ia]; pa < Ai[ia+1]; pa++)
         {
            for (int pb = Bi[ib]; pb < Bi[ib+1]; pb++)
            {
               C->Set(ia*hb + ib, Aj[pa]*wb + Bj[pb], Av[pa]*Bv[pb]);
            }
         }
      }
   }
   C->Finalize();
   return C;
}

SparseMatrix *KroneckerProductOperator::ToSparseMatrix() const
{
   // Factor 0 is the fastest index: A = A_{d-1} (x) ... (x) A_0.
   SparseMatrix *result = ToSparse(*factors[0]);
   for (int k = 1; k < factors.Size(); k++)
   {
      SparseMatrix *Ak = ToSparse(*factors[k]);
      SparseMatrix *next = Kron(*Ak, *result);
      delete Ak;
      delete result;
      result = next;
   }
   return result;
}

} // namespace mfem
