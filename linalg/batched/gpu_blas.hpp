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

#ifndef MFEM_GPU_BLAS_LINALG
#define MFEM_GPU_BLAS_LINALG

#include "batched.hpp"
#include "../../general/backends.hpp"
#include <cstddef> // std::nullptr_t

#if defined(MFEM_USE_CUDA)
#include <cublas_v2.h>
#elif defined(MFEM_USE_HIP)
#include <hipblas/hipblas.h>
#endif

namespace mfem
{

/// @brief Singleton class represented a cuBLAS or hipBLAS handle.
///
/// If MFEM is compiled without CUDA or HIP, then this class has no effect.
class GPUBlas
{
#if defined(MFEM_USE_CUDA)
   using HandleType = cublasHandle_t;
#elif defined(MFEM_USE_HIP)
   using HandleType = hipblasHandle_t;
#else
   using HandleType = std::nullptr_t;
#endif

   HandleType handle = nullptr; ///< The internal handle.
   GPUBlas(); ///< Create the handle.
   ~GPUBlas(); ///< Destroy the handle.
   static GPUBlas &Instance(); ///< Get the unique instance.
public:
   /// Return the handle, creating it if needed.
   static HandleType Handle();
   /// Enable atomic operations.
   static void EnableAtomics();
   /// Disable atomic operations.
   static void DisableAtomics();
};

#ifdef MFEM_USE_CUDA_OR_HIP

class GPUBlasBatchedLinAlg : public BatchedLinAlgBase
{
public:
   void AddMult(const DenseTensor &A, const Vector &x, Vector &y,
                real_t alpha = 1.0, real_t beta = 1.0,
                Op op = Op::N) const override;
   void Invert(DenseTensor &A) const override;
   void LUFactor(DenseTensor &A, Array<int> &P) const override;
   void LUSolve(const DenseTensor &LU, const Array<int> &P,
                Vector &x) const override;
};

/** @brief Batched matrix product on the device with cuBLAS or hipBLAS:
    C_b = alpha op(A_b) op(B_b) + beta C_b, for b = 0, ..., @a batch - 1.

    The matrices are column-major. op(A_b) is m x k, op(B_b) is k x n and C_b
    is m x n. Matrix A_b starts at @a A + b*stride_A, and similarly for B and C.
    A stride of 0 uses the same matrix for every b. The pointers must be device
    pointers. */
void GPUBlasGemmStridedBatched(bool trans_A, bool trans_B, int m, int n, int k,
                               real_t alpha, const real_t *A, int ld_A,
                               long long stride_A, const real_t *B, int ld_B,
                               long long stride_B, real_t beta, real_t *C,
                               int ld_C, long long stride_C, int batch);

#endif // MFEM_USE_CUDA_OR_HIP

} // namespace mfem

#endif // MFEM_GPU_BLAS_LINALG
