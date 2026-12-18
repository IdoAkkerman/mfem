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

#ifndef MFEM_FASTDIAG
#define MFEM_FASTDIAG

#include "../config/config.hpp"
#include "../general/array.hpp"
#include "densemat.hpp"
#include "operator.hpp"
#include "vector.hpp"

namespace mfem
{
class FastDiagonalizationSolver : public Solver
{
private:
   int nx, ny;
   real_t alpha, beta;
   DenseMatrix Qx, Qy;
   Vector lx, ly;
   Array<int> lex2glob;
   mutable DenseMatrix F, T, Y;

   void Init();

public:
   FastDiagonalizationSolver(const DenseMatrix &Qx_, const Vector &lx_,
                             const DenseMatrix &Qy_, const Vector &ly_,
                             real_t alpha_, real_t beta_,
                             const Array<int> &lex2glob_, int N);
#ifdef MFEM_USE_LAPACK
   FastDiagonalizationSolver(DenseMatrix Kx, DenseMatrix Mx,
                             DenseMatrix Ky, DenseMatrix My,
                             real_t alpha_, real_t beta_,
                             const Array<int> &lex2glob_, int N);
#endif
   // FD is built from 1D factors, so the operator is ignored.
   void SetOperator(const Operator &op) override { }

   void Mult(const Vector &b, Vector &x) const override;
};
} // namespace mfem

#endif
