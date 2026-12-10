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

#ifndef MFEM_DENSEMAT_GEN_EIGENSYSTEM_HPP
#define MFEM_DENSEMAT_GEN_EIGENSYSTEM_HPP

#include "../config/config.hpp"
#include "bandmatrix.hpp"
#include "densemat.hpp"
#include "vector.hpp"

namespace mfem
{

/// Generalized eigensystem solver for symmetric-definite dense matrices.
///
/// Solves K U = M U \f$\Lambda\f$, where K is symmetric and M is symmetric
/// positive definite. Eigenvectors are M-orthonormal: U^T M U = I and
/// U^T K U = \f$\Lambda\f$. Eigenvalues are returned in ascending order.
///
/// Requires MFEM_USE_LAPACK.
class DenseMatrixGenEigensystem
{
protected:
   DenseMatrix K_copy;
   DenseMatrix M_copy;
   Vector eigenvalues;
   DenseMatrix eigenvectors;
   bool evaluated;

public:
   /// Construct the generalized eigensystem for symmetric @a K and SPD @a M.
   DenseMatrixGenEigensystem(const DenseMatrix &K, const DenseMatrix &M);

   /// Compute eigenvalues (ascending order) and M-orthonormal eigenvectors.
   void Eval();

   /// Return the computed eigenvalues in ascending order.
   const Vector &Eigenvalues() const;

   /// Return the computed M-orthonormal eigenvectors stored column-wise.
   const DenseMatrix &Eigenvectors() const;
};

/// Generalized eigensystem solver for symmetric-definite band matrices.
///
/// Solves K U = M U \f$\Lambda\f$, where K and M are symmetric band matrices
/// and M is positive definite. K and M may have different bandwidths.
/// Eigenvectors are M-orthonormal: U^T M U = I and U^T K U = \f$\Lambda\f$.
/// Eigenvalues are returned in ascending order.
///
/// Requires MFEM_USE_LAPACK. LAPACK routine DSBGV/SSBGV is used internally;
/// it overwrites the packed band storage during factorization.
class BandMatrixGenEigensystem
{
protected:
   BandMatrix K_copy;
   BandMatrix M_copy;
   Vector eigenvalues;
   DenseMatrix eigenvectors;
   bool evaluated;

public:
   /// Construct the generalized eigensystem for symmetric band @a K and SPD band @a M.
   BandMatrixGenEigensystem(const BandMatrix &K, const BandMatrix &M);

   /// Compute eigenvalues (ascending order) and M-orthonormal eigenvectors.
   void Eval();

   /// Return the computed eigenvalues in ascending order.
   const Vector &Eigenvalues() const;

   /// Return the computed M-orthonormal eigenvectors stored column-wise.
   const DenseMatrix &Eigenvectors() const;
};

} // namespace mfem

#endif
