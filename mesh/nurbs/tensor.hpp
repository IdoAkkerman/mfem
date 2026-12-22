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

#ifndef MFEM_NURBS_NEW_TENSOR
#define MFEM_NURBS_NEW_TENSOR

#include "../../config/config.hpp"
#include "../../general/array.hpp"
#include "../../linalg/vector.hpp"
#include "../../linalg/sparsemat.hpp"

namespace mfem
{

namespace nurbs
{

/** @brief Apply the 1D operator @a A along direction @a d of a coefficient
    tensor.

    The tensor @a x has the sizes @a n (n[0] runs fastest) and @a ncomp
    components (slowest index): x[i0 + n0 (i1 + n1 i2) + c N]. @a A has
    n[d] columns and m rows. On return @a y has the same layout with n[d]
    replaced by m.

    This is the one generic tensor routine of the new NURBS core: knot
    insertion, degree elevation and 1D quadrature steps reduce to it. */
void ApplyAlongDirection(const SparseMatrix &A, int d, const Array<int> &n,
                         int ncomp, const Vector &x, Vector &y);

/** @brief Apply the Kronecker product of the 1D operators @a A (one per
    direction, A[0] acting on the fastest index) to the tensor @a x of
    sizes @a n with @a ncomp components. A null entry means the identity. */
void ApplyKronecker(const Array<const SparseMatrix*> &A, const Array<int> &n,
                    int ncomp, const Vector &x, Vector &y);

} // namespace nurbs

} // namespace mfem

#endif
