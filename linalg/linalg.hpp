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

#ifndef MFEM_LINALG
#define MFEM_LINALG

// Linear algebra header file

#include "auxiliary.hpp"
#include "bandmatrix.hpp"
#include "batched/batched.hpp"
#include "batched/gpu_blas.hpp"
#include "batched/solver.hpp"
#include "blockmatrix.hpp"
#include "blockoperator.hpp"
#include "blockvector.hpp"
#include "complex_densemat.hpp"
#include "complex_operator.hpp"
#include "constraints.hpp"
#include "densemat.hpp"
#include "filteredsolver.hpp"
#include "handle.hpp"
#include "invariants.hpp"
#include "kronecker.hpp"
#include "matrix.hpp"
#include "mma.hpp"
#include "multivector.hpp"
#include "ode.hpp"
#include "operator.hpp"
#include "ordering.hpp"
#include "particlevector.hpp"
#include "solvers.hpp"
#include "sparsemat.hpp"
#include "sparsesmoothers.hpp"
#include "symmat.hpp"
#include "tensor.hpp"
#include "vector.hpp"

#ifdef MFEM_USE_AMGX
#include "amgxsolver.hpp"
#endif

#ifdef MFEM_USE_SUNDIALS
#include "sundials.hpp"
#endif

#ifdef MFEM_USE_HIOP
#include "hiop.hpp"
#endif

#ifdef MFEM_USE_GINKGO
#include "ginkgo.hpp"
#endif

#ifdef MFEM_USE_MKL_PARDISO
#include "pardiso.hpp"
#endif

#ifdef MFEM_USE_MPI
#include "hypre.hpp"
#include "hypre_parcsr.hpp"

#ifdef MFEM_USE_MUMPS
#include "mumps.hpp"
#endif

#ifdef MFEM_USE_PETSC
#include "petsc.hpp"
#endif

#ifdef MFEM_USE_SLEPC
#include "slepc.hpp"
#endif

#ifdef MFEM_USE_SUPERLU
#include "superlu.hpp"
#endif

#ifdef MFEM_USE_STRUMPACK
#include "strumpack.hpp"
#endif

#ifdef MFEM_USE_MKL_CPARDISO
#include "cpardiso.hpp"
#endif

#endif // MFEM_USE_MPI

#ifdef MFEM_USE_CUDSS
#include "cudss.hpp"
#endif

#endif
