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

#ifndef MFEM_KRONECKER_BILINEARFORM
#define MFEM_KRONECKER_BILINEARFORM

#include "../config/config.hpp"
#include "../general/array.hpp"
#include "../linalg/densemat.hpp"
#include "../linalg/kronecker.hpp"
#include "bilinearform.hpp"
#include "bilinearform_ext.hpp"
#include <vector>

namespace mfem
{

/// BilinearFormExtension assembling scalar reaction-diffusion / Helmholtz forms
/// @f$ a(u, v) = c_d (\nabla u, \nabla v) + c_m (u, v) @f$ on an axis-aligned
/// tensor-product mesh as a sum of KroneckerProductOperator terms.
///
/// Supported finite element spaces (1D/2D/3D, serial, scalar, conforming):
/// - TensorBasisElement-backed H1_FECollection (uniform order, non-serendipity)
///   on straight vertex-defined axis-aligned Cartesian meshes
///   (Mesh::GetNodes() == nullptr).
/// - Single-patch NURBSFECollection with constant positive weights and an
///   axis-aligned separable control net with strictly increasing coordinates
///   (arbitrary per-axis orders >= 1 and knot multiplicities). On non-affine
///   graded NURBS patches of geometric order >= 2, 1D quadrature matches the
///   true separable integral and may differ from DiffusionIntegrator by
///   quadrature error.
///
/// Supported domain integrators: unmarked constant-scalar DiffusionIntegrator
/// and MassIntegrator with default integration rules. When both are present,
/// the mass term is folded into axis 0 so only @a dim Kronecker products are
/// evaluated per Mult(). FormSystemMatrix() supports DiagonalPolicy::DIAG_ONE
/// and DiagonalPolicy::DIAG_ZERO; FormLinearSystem() requires
/// DiagonalPolicy::DIAG_ONE.
///
/// Input and output vectors may reside on host or device and are synchronized
/// through MFEM's memory manager; factor products execute on the host. Under
/// MFEM_THREAD_SAFE, Mult(), MultTranspose(), AddMult(), AddMultTranspose(),
/// and AssembleDiagonal() use local host scratch buffers and are safe for
/// concurrent calls with host-valid vectors on the same instance (assuming
/// KroneckerProductOperator executes purely on host without touching
/// MemoryManager).
class KroneckerBilinearFormExtension : public BilinearFormExtension
{
protected:
   int dim = 0;
   real_t diff_coeff = real_t(0);
   real_t mass_coeff = real_t(0);
   real_t outer_scale = real_t(0);
   real_t other_term_scale = real_t(0);
   bool assembled = false;
   bool identity_perm = true;

   // Unscaled symmetric 1D mass and stiffness matrices in 1D lexicographic
   // DOF order. Declared before kron_ops so factor pointers stay valid until
   // kron_ops is destroyed.
   std::vector<DenseMatrix> M_1d;
   std::vector<DenseMatrix> K_1d;

   // Combined axis-0 factor (diff_coeff * K_0 + mass_coeff * M_0) when both
   // diffusion and mass terms are active, eliminating an extra Kronecker term.
   DenseMatrix K0_shifted;

   // Active Kronecker terms (term 0 always has internal scale 1).
   std::vector<KroneckerProductOperator> kron_ops;

   // Maps global lexicographic DOF index (axis 0 fastest) to MFEM DOF index.
   Array<int> lex_to_mfem;

#ifndef MFEM_THREAD_SAFE
   // Host-only scratch storage kept outside MFEM's MemoryManager.
   mutable std::vector<real_t> x_lex_buf;
   mutable std::vector<real_t> y_lex_buf;
#endif

   // Shared implementation for Mult, MultTranspose, AddMult, AddMultTranspose.
   void MultImpl(const Vector &x, Vector &y,
                 bool transpose, bool add, real_t scale) const;

public:
   using Operator::FormLinearSystem;

   explicit KroneckerBilinearFormExtension(BilinearForm *form);

   // Non-copyable and non-movable because kron_ops holds pointers to M_1d,
   // K_1d, and K0_shifted.
   KroneckerBilinearFormExtension(
      const KroneckerBilinearFormExtension &) = delete;
   KroneckerBilinearFormExtension &operator=(
      const KroneckerBilinearFormExtension &) = delete;
   KroneckerBilinearFormExtension(
      KroneckerBilinearFormExtension &&) = delete;
   KroneckerBilinearFormExtension &operator=(
      KroneckerBilinearFormExtension &&) = delete;

   MemoryClass GetMemoryClass() const override { return MemoryClass::HOST; }

   void Assemble() override;

   void AssembleDiagonal(Vector &diag) const override;

   void FormSystemMatrix(const Array<int> &ess_tdof_list,
                         OperatorHandle &A) override;

   void FormLinearSystem(const Array<int> &ess_tdof_list,
                         Vector &x, Vector &b,
                         OperatorHandle &A, Vector &X, Vector &B,
                         int copy_interior = 0) override;

   void Mult(const Vector &x, Vector &y) const override;
   void MultTranspose(const Vector &x, Vector &y) const override;
   void AddMult(const Vector &x, Vector &y,
                const real_t alpha = real_t(1)) const override;
   void AddMultTranspose(const Vector &x, Vector &y,
                         const real_t alpha = real_t(1)) const override;

   void Update() override;

   /// Return true if Assemble() has completed and not been invalidated by
   /// Update().
   bool IsAssembled() const { return assembled; }

   /// Return the assembled unscaled 1D mass matrix along axis @a d.
   const DenseMatrix &GetMass1D(int d) const;

   /// Return the assembled unscaled 1D stiffness matrix along axis @a d.
   const DenseMatrix &GetStiffness1D(int d) const;

   /// Return the summed scalar diffusion coefficient @f$ c_d @f$.
   real_t GetDiffusionCoefficient() const;

   /// Return the summed scalar mass coefficient @f$ c_m @f$.
   real_t GetMassCoefficient() const;

   /// Return the global lexicographic-to-MFEM DOF permutation.
   const Array<int> &GetLexToMFEM() const;
};

/// BilinearForm specialization using KroneckerBilinearFormExtension for
/// serial tensor-product Cartesian H1 and single-patch NURBS reaction-diffusion
/// forms.
///
/// Usage mirrors BilinearForm: register DiffusionIntegrator and/or
/// MassIntegrator domain terms, call Assemble(), then call FormLinearSystem(),
/// Mult(), and RecoverFEMSolution(). Unlike BilinearForm (which defaults to
/// DiagonalPolicy::DIAG_KEEP), this constructor sets DiagonalPolicy::DIAG_ONE.
/// GetAssemblyLevel() reports AssemblyLevel::NONE because no dedicated
/// AssemblyLevel enumerator is added. Direct calls to SetAssemblyLevel() are
/// deleted; note that BilinearForm::SetAssemblyLevel() is non-virtual, so
/// calling it through a base BilinearForm reference will replace the extension.
class KroneckerBilinearForm : public BilinearForm
{
public:
   /// Construct a Kronecker-assembled bilinear form on FE space @a f.
   explicit KroneckerBilinearForm(FiniteElementSpace *f);

   void SetAssemblyLevel(AssemblyLevel assembly_level) = delete;

   /// Access the underlying KroneckerBilinearFormExtension.
   const KroneckerBilinearFormExtension &GetKroneckerExtension() const;
};

} // namespace mfem

#endif // MFEM_KRONECKER_BILINEARFORM
