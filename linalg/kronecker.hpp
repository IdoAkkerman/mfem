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

#ifndef MFEM_KRONECKER
#define MFEM_KRONECKER

#include "../config/config.hpp"
#include "../general/array.hpp"
#include "../general/error.hpp"
#include "bandmatrix.hpp"
#include "densemat.hpp"
#include "operator.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <variant>

namespace mfem
{

/// Non-templated base class providing shared contraction kernels and
/// configuration for KroneckerProductOperator.
///
/// Execution is host-only (`MemoryClass::HOST`).
class KroneckerProductOperatorBase : public Operator
{
public:
   /// Inner contraction backend selection (used for DenseMatrix factors).
   enum class ContractionBackend
   {
      Auto,      ///< Hybrid: BLAS for larger GEMMs, BlockedCPP for small.
      BLAS,      ///< Force BLAS GEMM when MFEM_USE_LAPACK is enabled.
      BlockedCPP ///< Pure C++ L1-tiled, register-blocked kernel.
   };

   /// Detected factor symmetry exploited by even-odd decomposition.
   enum class SymmetryType
   {
      None,           ///< No usable symmetry detected (or BandMatrix factor).
      RowEvenOdd,     ///< Each row is either even or odd (palindromic).
      ColEvenOdd,     ///< Each column is either even or odd (palindromic).
      Centrosymmetric ///< Satisfies \f$ A_{m-1-i, n-1-j} = A_{i,j} \f$.
   };

   /// Return whether the contraction backend @a b is available in this build.
   static bool IsBackendAvailable(ContractionBackend b);

   /// Select contraction kernel backend (`Auto`, `BLAS`, or `BlockedCPP`).
   ///
   /// Applies to `DenseMatrix` factors (`BandMatrix` factors always use the
   /// dedicated banded contraction kernel). If `ContractionBackend::BLAS` is
   /// requested without `MFEM_USE_LAPACK`, a warning is emitted and
   /// `BlockedCPP` is selected.
   void SetBackend(ContractionBackend b);

   /// Return currently active contraction backend.
   ContractionBackend GetBackend() const { return backend; }

   /// Enable or disable automatic even-odd symmetry acceleration for
   /// `DenseMatrix` factors.
   void SetUseEvenOdd(bool enable) { use_even_odd = enable; }

   /// Return whether automatic even-odd symmetry acceleration is enabled.
   bool GetUseEvenOdd() const { return use_even_odd; }

protected:
   /// Supported per-mode factor matrix types.
   using FactorMatrix = std::variant<DenseMatrix, BandMatrix>;

   /// Column chunk size used by the L == 1 even-odd contraction path.
   static constexpr size_t kEvenOddRChunk = 128;

   /// Single mode contraction step descriptor.
   struct ModeStep
   {
      int mode = 0; ///< Factor index in `[0, N)`.
      size_t L = 1; ///< Product of dimensions to the left of @a mode.
      size_t R = 1; ///< Product of dimensions to the right of @a mode.
      size_t m = 0; ///< Output rows of factor @a mode.
      size_t n = 0; ///< Input columns of factor @a mode.
   };

   /// Precomputed even-odd decomposition for a single DenseMatrix factor.
   struct EvenOddFactor
   {
      SymmetryType type = SymmetryType::None; ///< Detected symmetry class.
      DenseMatrix a_even;  ///< Reduced even-part factor matrix.
      DenseMatrix a_odd;   ///< Reduced odd-part factor matrix.
      Array<int> even_idx; ///< Row or column indices belonging to even part.
      Array<int> odd_idx;  ///< Row or column indices belonging to odd part.
   };

   ContractionBackend backend; ///< Active dense contraction backend.
   bool use_even_odd;          ///< Toggle for even-odd acceleration.

   /// Default constructor initializing backend to `Auto` and even-odd enabled.
   KroneckerProductOperatorBase()
      : Operator(), backend(ContractionBackend::Auto), use_even_odd(true) {}

   /// Multiply two `size_t` values, aborting on unsigned overflow.
   static size_t CheckedMulSize(size_t a, size_t b);

   /// Convert @a v to `int`, aborting if it exceeds `INT_MAX`.
   static int CheckedSizeToInt(size_t v);

   /// Return the number of rows of factor @a mat.
   static int FactorHeight(const FactorMatrix &mat);

   /// Return the number of columns of factor @a mat.
   static int FactorWidth(const FactorMatrix &mat);

   /// Return a base `Matrix` reference to factor @a mat.
   static const Matrix &FactorAsMatrix(const FactorMatrix &mat);

   /// Return estimated per-vector multiply work for contraction ordering.
   static double FactorWork(const FactorMatrix &mat);

   /// Validate factor @a src, sync it to host, and compute its transpose @a dst.
   static void ValidateAndTranspose(const FactorMatrix &src, FactorMatrix &dst);

   /// Analyze factor @a mat for even-odd symmetry and populate @a eo.
   ///
   /// For `BandMatrix` factors, @a eo is set to `SymmetryType::None`.
   /// For `DenseMatrix` factors, symmetry is detected up to a relative
   /// tolerance of \f$ 32 \epsilon \max |A_{ij}| \f$ in single precision and
   /// \f$ 1000 \epsilon \max |A_{ij}| \f$ in double precision.
   static void BuildEvenOdd(const FactorMatrix &mat, EvenOddFactor &eo);

   /// Compute required even-odd input and output scratch sizes for step @a st.
   static void ComputeEvenOddScratch(const ModeStep &st, const EvenOddFactor &eo,
                                     size_t &in_size, size_t &out_size);

   /// Apply a single contraction step @a st using factor @a mat or @a eo.
   void ApplyMode(const ModeStep &st, const FactorMatrix &mat,
                  const EvenOddFactor &eo, const real_t *in_ptr, real_t *out_ptr,
                  Vector &eo_in_buf, Vector &eo_out_buf) const;

private:
   /// Decide whether to dispatch a dense contraction to BLAS GEMM.
   bool ShouldUseBLAS(size_t L, size_t R, size_t m, size_t n) const;

   /// Contract dense mode `(L, n, R) -> (L, m, R)` with host pointers.
   void ContractDense(size_t L, size_t R, size_t m, size_t n,
                      const real_t *a_ptr, const real_t *x_ptr,
                      real_t *y_ptr) const;

   /// Wrapper around Fortran `dgemm_` / `sgemm_` when `MFEM_USE_LAPACK` is set.
   static void CallGemm(char transa, char transb, int M, int N_col, int K,
                        const real_t *A, int lda, const real_t *B, int ldb,
                        real_t *C, int ldc);

   /// Perform dense mode contraction via BLAS GEMM.
   static void ContractBLAS(size_t L, size_t R, size_t m, size_t n,
                            const real_t *a_ptr, const real_t *x_ptr,
                            real_t *y_ptr);

   /// Perform dense mode contraction via cache-tiled C++ kernel.
   static void ContractBlockedCPP(size_t L, size_t R, size_t m, size_t n,
                                  const real_t *a_ptr, const real_t *x_ptr,
                                  real_t *y_ptr);

   /// Perform banded mode contraction directly on `BandMatrix` host storage.
   static void ContractBand(size_t L, size_t R, size_t m, size_t n, size_t bw,
                            const real_t *a_ptr, const real_t *x_ptr,
                            real_t *y_ptr);

   /// Perform symmetry-accelerated dense mode contraction using @a eo.
   void ApplyEvenOdd(size_t L, size_t R, size_t m, size_t n,
                     const EvenOddFactor &eo, const real_t *x_ptr, real_t *y_ptr,
                     Vector &eo_in_buf, Vector &eo_out_buf) const;
};

/// Matrix-free Kronecker product operator
/// \f$ (D_{N-1} \otimes \dots \otimes D_0) \f$ supporting any combination of
/// `DenseMatrix` and `BandMatrix` factors.
///
/// Execution is host-only (`MemoryClass::HOST`). Thread safety of concurrent
/// `Mult()` and `MultTranspose()` calls is supported when MFEM is built with
/// `MFEM_THREAD_SAFE`. Input and output vectors must either be non-overlapping
/// or refer to the same `Vector` object (`&x == &y`).
template <int N>
class KroneckerProductOperator : public KroneckerProductOperatorBase
{
   static_assert(N > 0,
                 "KroneckerProductOperator requires at least one matrix.");

public:
   /// Construct from @a N factor matrices `(D_0, ..., D_{N-1})` representing
   /// \f$ (D_{N-1} \otimes \dots \otimes D_0) \f$.
   ///
   /// Each argument must be a `DenseMatrix` or `BandMatrix`. Factor matrices
   /// are moved; `DenseMatrix` factors are analyzed for even-odd
   /// symmetry (disable with `SetUseEvenOdd(false)` for exact full-matrix
   /// application), while `BandMatrix` factors use a banded contraction kernel.
   template <typename... T,
             std::enable_if_t<(sizeof...(T) == static_cast<size_t>(N)) &&
                              ((std::is_same_v<T, DenseMatrix> ||
                                std::is_same_v<T, BandMatrix>) &&
                               ...),
                              int> = 0>
   explicit KroneckerProductOperator(const T &...mats)
      : KroneckerProductOperatorBase(), matrices{FactorMatrix(mats)...}
   {
      size_t h = 1;
      size_t w = 1;
      for (size_t k = 0; k < kNumFactors; ++k)
      {
         ValidateAndTranspose(matrices[k], matrices_t[k]);
         h = CheckedMulSize(h, static_cast<size_t>(FactorHeight(matrices[k])));
         w = CheckedMulSize(w, static_cast<size_t>(FactorWidth(matrices[k])));

         BuildEvenOdd(matrices[k], eo_fwd[k]);
         BuildEvenOdd(matrices_t[k], eo_adj[k]);
      }

      height = CheckedSizeToInt(h);
      width = CheckedSizeToInt(w);

      mult_plan = BuildPlan(matrices, eo_fwd);
      trans_plan = BuildPlan(matrices_t, eo_adj);

#ifndef MFEM_THREAD_SAFE
      if constexpr (N == 1)
      {
         if (height == width)
         {
            buf_a.SetSize(width);
         }
      }
      else
      {
         const int peak = std::max(mult_plan.max_inter, trans_plan.max_inter);
         if (peak > 0)
         {
            buf_a.SetSize(peak);
            if constexpr (N >= 3)
            {
               buf_b.SetSize(peak);
            }
         }
      }

      const int peak_eo_in = std::max(mult_plan.max_eo_in, trans_plan.max_eo_in);
      const int peak_eo_out =
         std::max(mult_plan.max_eo_out, trans_plan.max_eo_out);
      if (peak_eo_in > 0)
      {
         eo_in.SetSize(peak_eo_in);
      }
      if (peak_eo_out > 0)
      {
         eo_out.SetSize(peak_eo_out);
      }
#endif
   }

   /// Compute \f$ y = (D_{N-1} \otimes \dots \otimes D_0) x \f$.
   void Mult(const Vector &x, Vector &y) const override
   {
      MFEM_VERIFY(x.Size() == width,
                  "Input vector size and operator width must match.");
      MFEM_VERIFY(y.Size() == height,
                  "Output vector size and operator height must match.");
      ApplyPlan(mult_plan, matrices, eo_fwd, x, y);
   }

   /// Compute \f$ y = (D_{N-1}^T \otimes \dots \otimes D_0^T) x \f$.
   void MultTranspose(const Vector &x, Vector &y) const override
   {
      MFEM_VERIFY(x.Size() == height,
                  "Input vector size and operator height must match.");
      MFEM_VERIFY(y.Size() == width,
                  "Output vector size and operator width must match.");
      ApplyPlan(trans_plan, matrices_t, eo_adj, x, y);
   }

   /// Return read-only base `Matrix` reference to factor @a mode.
   const Matrix &GetMatrix(int mode) const
   {
      MFEM_VERIFY(mode >= 0 && mode < N, "Mode index out of range.");
      return FactorAsMatrix(matrices[static_cast<size_t>(mode)]);
   }

   /// Return detected even-odd symmetry type for factor @a mode.
   SymmetryType GetSymmetryType(int mode, bool transpose = false) const
   {
      MFEM_VERIFY(mode >= 0 && mode < N, "Mode index out of range.");
      const size_t idx = static_cast<size_t>(mode);
      return transpose ? eo_adj[idx].type : eo_fwd[idx].type;
   }

private:
   /// Number of Kronecker factors as `size_t` for `std::array` sizing.
   static constexpr size_t kNumFactors = static_cast<size_t>(N);

   /// Precomputed contraction order and peak scratch requirements.
   struct ContractionPlan
   {
      std::array<ModeStep, kNumFactors> steps; ///< Ordered contraction steps.
      int max_inter = 0;                       ///< Peak intermediate size.
      int max_eo_in = 0;                       ///< Peak even-odd input buf.
      int max_eo_out = 0;                      ///< Peak even-odd output buf.
   };

   std::array<FactorMatrix, kNumFactors> matrices;   ///< Forward factors.
   std::array<FactorMatrix, kNumFactors> matrices_t; ///< Transposed factors.
   ContractionPlan mult_plan;                        ///< Forward plan.
   ContractionPlan trans_plan;                       ///< Transpose plan.
   std::array<EvenOddFactor, kNumFactors> eo_fwd;    ///< Forward even-odd.
   std::array<EvenOddFactor, kNumFactors> eo_adj;    ///< Transpose even-odd.

#ifndef MFEM_THREAD_SAFE
   mutable Vector buf_a;  ///< Ping-pong scratch buffer A (or N==1 copy buf).
   mutable Vector buf_b;  ///< Ping-pong scratch buffer B (N >= 3).
   mutable Vector eo_in;  ///< Preallocated even-odd input scratch buffer.
   mutable Vector eo_out; ///< Preallocated even-odd output scratch buffer.
#endif

   /// Build contraction order and compute peak scratch requirements.
   static ContractionPlan
   BuildPlan(const std::array<FactorMatrix, kNumFactors> &mats,
             const std::array<EvenOddFactor, kNumFactors> &eos)
   {
      std::array<size_t, kNumFactors> order;
      std::array<size_t, kNumFactors> cur_dims;
      std::array<double, kNumFactors> work;
      for (size_t k = 0; k < kNumFactors; ++k)
      {
         order[k] = k;
         cur_dims[k] = static_cast<size_t>(FactorWidth(mats[k]));
         work[k] = FactorWork(mats[k]);
      }

      // Contract modes in optimal Smith-rule order: (m - n) / work ascending.
      // Use double for the dimension/work heuristic independent of real_t.
      std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b)
      {
         const double ma = static_cast<double>(FactorHeight(mats[a]));
         const double na = static_cast<double>(FactorWidth(mats[a]));
         const double mb = static_cast<double>(FactorHeight(mats[b]));
         const double nb = static_cast<double>(FactorWidth(mats[b]));
         return (ma - na) / work[a] < (mb - nb) / work[b];
      });

      ContractionPlan plan;
      size_t max_inter = 0;
      size_t max_eo_in = 0;
      size_t max_eo_out = 0;

      for (size_t s = 0; s < kNumFactors; ++s)
      {
         const size_t mode = order[s];
         size_t L = 1;
         for (size_t p = 0; p < mode; ++p)
         {
            L = CheckedMulSize(L, cur_dims[p]);
         }
         size_t R = 1;
         for (size_t p = mode + 1; p < kNumFactors; ++p)
         {
            R = CheckedMulSize(R, cur_dims[p]);
         }

         const size_t m = static_cast<size_t>(FactorHeight(mats[mode]));
         const size_t n = static_cast<size_t>(FactorWidth(mats[mode]));
         plan.steps[s] = ModeStep{static_cast<int>(mode), L, R, m, n};
         cur_dims[mode] = m;

         if (s + 1 < kNumFactors)
         {
            const size_t inter = CheckedMulSize(CheckedMulSize(L, m), R);
            max_inter = std::max(max_inter, inter);
         }

         size_t eo_in_req = 0;
         size_t eo_out_req = 0;
         ComputeEvenOddScratch(plan.steps[s], eos[mode], eo_in_req, eo_out_req);
         max_eo_in = std::max(max_eo_in, eo_in_req);
         max_eo_out = std::max(max_eo_out, eo_out_req);
      }

      plan.max_inter = CheckedSizeToInt(max_inter);
      plan.max_eo_in = CheckedSizeToInt(max_eo_in);
      plan.max_eo_out = CheckedSizeToInt(max_eo_out);
      return plan;
   }

   /// Execute contraction @a plan on @a x and write result to @a y.
   void ApplyPlan(const ContractionPlan &plan,
                  const std::array<FactorMatrix, kNumFactors> &mats,
                  const std::array<EvenOddFactor, kNumFactors> &eos,
                  const Vector &x, Vector &y) const
   {
#ifndef MFEM_THREAD_SAFE
      Vector &eo_in_ref = eo_in;
      Vector &eo_out_ref = eo_out;
#else
      Vector local_eo_in(use_even_odd ? plan.max_eo_in : 0);
      Vector local_eo_out(use_even_odd ? plan.max_eo_out : 0);
      Vector &eo_in_ref = local_eo_in;
      Vector &eo_out_ref = local_eo_out;
#endif

      if constexpr (N == 1)
      {
         const real_t *in_ptr = nullptr;
#ifdef MFEM_THREAD_SAFE
         Vector local_copy;
#endif
         if (&x == &y)
         {
#ifndef MFEM_THREAD_SAFE
            Vector &copy_buf = buf_a;
#else
            local_copy.SetSize(x.Size());
            Vector &copy_buf = local_copy;
#endif
            MFEM_ASSERT(copy_buf.Size() >= x.Size(),
                        "In-place scratch buffer too small.");
            std::copy_n(x.HostRead(), x.Size(), copy_buf.HostWrite());
            in_ptr = copy_buf.HostRead();
         }
         else
         {
            in_ptr = x.HostRead();
         }
         real_t *out_ptr = y.HostWrite();
         const ModeStep &st = plan.steps[0];
         const size_t mode = static_cast<size_t>(st.mode);
         ApplyMode(st, mats[mode], eos[mode], in_ptr, out_ptr, eo_in_ref,
                   eo_out_ref);
      }
      else
      {
#ifndef MFEM_THREAD_SAFE
         Vector &a_buf = buf_a;
#else
         Vector a_buf(plan.max_inter);
#endif

         // Zero-copy boundary modes: x -> a_buf -> ... -> y.
         const real_t *cur_in = x.HostRead();
         real_t *cur_out = a_buf.HostWrite();
         {
            const ModeStep &st = plan.steps[0];
            const size_t mode = static_cast<size_t>(st.mode);
            ApplyMode(st, mats[mode], eos[mode], cur_in, cur_out, eo_in_ref,
                      eo_out_ref);
         }

         if constexpr (N >= 3)
         {
#ifndef MFEM_THREAD_SAFE
            Vector &b_buf = buf_b;
#else
            Vector b_buf(plan.max_inter);
#endif
            bool a_is_src = true;
            for (size_t s = 1; s + 1 < kNumFactors; ++s)
            {
               cur_in = a_is_src ? a_buf.HostRead() : b_buf.HostRead();
               cur_out = a_is_src ? b_buf.HostWrite() : a_buf.HostWrite();
               const ModeStep &st = plan.steps[s];
               const size_t mode = static_cast<size_t>(st.mode);
               ApplyMode(st, mats[mode], eos[mode], cur_in, cur_out, eo_in_ref,
                         eo_out_ref);
               a_is_src = !a_is_src;
            }
            cur_in = a_is_src ? a_buf.HostRead() : b_buf.HostRead();
         }
         else
         {
            cur_in = a_buf.HostRead();
         }

         cur_out = y.HostWrite();
         {
            const ModeStep &st = plan.steps[kNumFactors - 1];
            const size_t mode = static_cast<size_t>(st.mode);
            ApplyMode(st, mats[mode], eos[mode], cur_in, cur_out, eo_in_ref,
                      eo_out_ref);
         }
      }
   }
};

template <
   typename... T,
   std::enable_if_t<(sizeof...(T) > 0) && ((std::is_same_v<T, DenseMatrix> ||
                                            std::is_same_v<T, BandMatrix>) &&
                                           ...),
   int> = 0>
          KroneckerProductOperator(const T &...)
          -> KroneckerProductOperator<static_cast<int>(sizeof...(T))>;

} // namespace mfem

#endif // MFEM_KRONECKER
