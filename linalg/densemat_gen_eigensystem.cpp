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

#include "densemat_gen_eigensystem.hpp"
#include "../general/error.hpp"
#include "../general/globals.hpp"
#include "lapack.hpp"

using namespace std;

namespace mfem
{

DenseMatrixGenEigensystem::DenseMatrixGenEigensystem(
   const DenseMatrix &K, const DenseMatrix &M)
   : evaluated(false)
{
   MFEM_VERIFY(K.Height() == K.Width(),
               "DenseMatrixGenEigensystem requires a square matrix K.");
   MFEM_VERIFY(M.Height() == M.Width(),
               "DenseMatrixGenEigensystem requires a square matrix M.");
   MFEM_VERIFY(K.Height() > 0,
               "DenseMatrixGenEigensystem requires non-empty matrices.");
   MFEM_VERIFY(K.Height() == M.Height(),
               "DenseMatrixGenEigensystem requires K and M to have "
               "identical dimensions.");
   K_copy = K;
   M_copy = M;
}

void DenseMatrixGenEigensystem::Eval()
{
#ifdef MFEM_USE_LAPACK
   int    N      = K_copy.Width();
   int    ITYPE  = 1;
   char   JOBZ   = 'V';
   char   UPLO   = 'U';
   int    LDA    = N;
   int    LDB    = N;
   int    LWORK  = -1;
   int    INFO;
   real_t QWORK;

   eigenvectors = K_copy;
   DenseMatrix M_work(M_copy);
   eigenvalues.SetSize(N);

   real_t *A = eigenvectors.Data();
   real_t *B = M_work.Data();
   real_t *W = eigenvalues.GetData();

   MFEM_LAPACK_PREFIX(sygv_)(&ITYPE, &JOBZ, &UPLO, &N, A, &LDA, B, &LDB,
                             W, &QWORK, &LWORK, &INFO);

   LWORK = (int) QWORK;
   real_t *WORK = new real_t[LWORK];

   MFEM_LAPACK_PREFIX(sygv_)(&ITYPE, &JOBZ, &UPLO, &N, A, &LDA, B, &LDB,
                             W, WORK, &LWORK, &INFO);

   delete [] WORK;

   if (INFO != 0)
   {
      mfem::err << "DenseMatrixGenEigensystem::Eval: SYGV error code: "
                << INFO << endl;
      mfem_error();
   }

   evaluated = true;
#else
   mfem_error("DenseMatrixGenEigensystem::Eval: Compiled without LAPACK.");
#endif
}

const Vector &DenseMatrixGenEigensystem::Eigenvalues() const
{
   MFEM_VERIFY(evaluated,
               "DenseMatrixGenEigensystem::Eval() must be called before "
               "Eigenvalues().");
   return eigenvalues;
}

const DenseMatrix &DenseMatrixGenEigensystem::Eigenvectors() const
{
   MFEM_VERIFY(evaluated,
               "DenseMatrixGenEigensystem::Eval() must be called before "
               "Eigenvectors().");
   return eigenvectors;
}

} // namespace mfem
