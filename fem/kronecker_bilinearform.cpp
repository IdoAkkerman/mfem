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

#include "kronecker_bilinearform.hpp"
#include "bilinearform.hpp"
#include "bilininteg.hpp"
#include "fe_coll.hpp"
#include "../mesh/mesh.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace mfem
{

void GetLexicographicDofOrdering(const FiniteElementSpace &fes,
                                 Array<int> &lex)
{
   MFEM_VERIFY(fes.GetVDim() == 1, "Only scalar spaces are supported.");

   const int dim = fes.GetMesh()->SpaceDimension();
   const int ndofs = fes.GetNDofs();

   // Physical coordinates of the node of every dof, one column per dof.
   DenseMatrix coords(dim, ndofs);
   Array<int> dofs;
   Vector phys(dim);
   for (int e = 0; e < fes.GetNE(); e++)
   {
      fes.GetElementDofs(e, dofs);
      const IntegrationRule &nodes = fes.GetFE(e)->GetNodes();
      ElementTransformation *T = fes.GetElementTransformation(e);
      for (int i = 0; i < dofs.Size(); i++)
      {
         T->Transform(nodes.IntPoint(i), phys);
         coords.SetCol(dofs[i], phys);
      }
   }

   // Sort by z, then y, then x, treating nearly equal coordinates as equal.
   const real_t tol = 1e-10 * std::max(coords.MaxMaxNorm(), real_t(1));
   lex.SetSize(ndofs);
   std::iota(lex.begin(), lex.end(), 0);
   std::stable_sort(lex.begin(), lex.end(), [&](int a, int b)
   {
      for (int d = dim - 1; d >= 0; d--)
      {
         const real_t diff = coords(d, a) - coords(d, b);
         if (std::abs(diff) > tol) { return diff < 0; }
      }
      return false;
   });
}

void AssembleKronecker1DFactors(int num_elements, int order, real_t length,
                                bool remove_boundary, DenseMatrix &mass,
                                DenseMatrix &stiffness)
{
   MFEM_VERIFY(num_elements > 0, "The number of elements must be positive.");
   MFEM_VERIFY(order > 0, "The polynomial order must be positive.");
   MFEM_VERIFY(length > 0, "The interval length must be positive.");

   Mesh mesh = Mesh::MakeCartesian1D(num_elements, length);
   H1_FECollection fec(order, 1);
   FiniteElementSpace fes(&mesh, &fec);

   // Exact for the degree 2 * order integrands of both forms.
   const IntegrationRule &ir = IntRules.Get(Geometry::SEGMENT, 2*order + 1);

   BilinearForm m_form(&fes);
   MassIntegrator *m_integ = new MassIntegrator;
   m_integ->SetIntRule(&ir);
   m_form.AddDomainIntegrator(m_integ);
   m_form.Assemble();
   m_form.Finalize();

   BilinearForm k_form(&fes);
   DiffusionIntegrator *k_integ = new DiffusionIntegrator;
   k_integ->SetIntRule(&ir);
   k_form.AddDomainIntegrator(k_integ);
   k_form.Assemble();
   k_form.Finalize();

   DenseMatrix m_full, k_full;
   m_form.SpMat().ToDenseMatrix(m_full);
   k_form.SpMat().ToDenseMatrix(k_full);

   Array<int> lex;
   GetLexicographicDofOrdering(fes, lex);

   // The boundary dofs are the first and last in lexicographic order.
   const int offset = remove_boundary ? 1 : 0;
   const int size = lex.Size() - 2*offset;
   MFEM_VERIFY(size > 0, "No dofs left after removing the boundary.");

   mass.SetSize(size);
   stiffness.SetSize(size);
   for (int j = 0; j < size; j++)
   {
      const int col = lex[j + offset];
      for (int i = 0; i < size; i++)
      {
         const int row = lex[i + offset];
         mass(i, j) = m_full(row, col);
         stiffness(i, j) = k_full(row, col);
      }
   }
}

KroneckerDiffusionOperator::KroneckerDiffusionOperator(int nx, int ny,
                                                       int order, real_t lx,
                                                       real_t ly,
                                                       bool remove_boundary)
{
   DenseMatrix mx, kx, my, ky;
   AssembleKronecker1DFactors(nx, order, lx, remove_boundary, mx, kx);
   AssembleKronecker1DFactors(ny, order, ly, remove_boundary, my, ky);

   // KroneckerProductOperator(D_0, D_1) represents D_1 (x) D_0, with D_0
   // acting on the fastest (x) index of the lexicographic ordering.
   term_x.reset(new KroneckerProductOperator<2>(kx, my));
   term_y.reset(new KroneckerProductOperator<2>(mx, ky));

   height = width = term_x->Height();
   tmp.SetSize(height);
}

void KroneckerDiffusionOperator::Mult(const Vector &x, Vector &y) const
{
   MFEM_ASSERT(&x != &y, "In-place application is not supported.");
   term_x->Mult(x, y);
   term_y->Mult(x, tmp);
   y += tmp;
}

} // namespace mfem