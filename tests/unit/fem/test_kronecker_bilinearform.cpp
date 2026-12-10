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

#include "mfem.hpp"
#include "unit_tests.hpp"

using namespace mfem;

TEST_CASE("KroneckerDiffusionOperator matches BilinearForm",
          "[Kronecker][BilinearForm]")
{
   const int order = GENERATE(1, 2, 3);
   const int nx = 4, ny = 3;
   const real_t lx = 1.0, ly = 2.0;

   Mesh mesh = Mesh::MakeCartesian2D(nx, ny, Element::QUADRILATERAL, false,
                                     lx, ly);
   H1_FECollection fec(order, 2);
   FiniteElementSpace fes(&mesh, &fec);

   // Same exact quadrature as the 1D factors, so both sides must agree.
   BilinearForm a(&fes);
   DiffusionIntegrator *integ = new DiffusionIntegrator;
   integ->SetIntRule(&IntRules.Get(Geometry::SQUARE, 2*order + 1));
   a.AddDomainIntegrator(integ);
   a.Assemble();
   a.Finalize();

   Array<int> lex;
   GetLexicographicDofOrdering(fes, lex);
   const int ndofs = lex.Size();
   const int px = nx*order + 1;
   const int py = ny*order + 1;
   REQUIRE(ndofs == px*py);

   Vector x_lex(ndofs);
   x_lex.Randomize(1);
   Vector x(ndofs), y(ndofs);

   SECTION("Natural boundary conditions")
   {
      KroneckerDiffusionOperator kron(nx, ny, order, lx, ly, false);
      REQUIRE(kron.Height() == ndofs);

      for (int i = 0; i < ndofs; i++) { x(lex[i]) = x_lex(i); }
      a.Mult(x, y);

      Vector y_kron(ndofs);
      kron.Mult(x_lex, y_kron);
      for (int i = 0; i < ndofs; i++) { y_kron(i) -= y(lex[i]); }
      REQUIRE(y_kron.Normlinf() < 1e-10);
   }

   SECTION("Homogeneous Dirichlet boundary conditions")
   {
      KroneckerDiffusionOperator kron(nx, ny, order, lx, ly, true);
      const int ix = px - 2;
      const int iy = py - 2;
      REQUIRE(kron.Height() == ix*iy);

      // Embed an interior vector into the full space with zero boundary
      // values, then compare the interior entries of both results.
      Vector x_int(ix*iy), y_int(ix*iy);
      x = 0.0;
      for (int j = 0; j < iy; j++)
      {
         for (int i = 0; i < ix; i++)
         {
            const int full = (i + 1) + px*(j + 1);
            x_int(i + ix*j) = x_lex(full);
            x(lex[full]) = x_lex(full);
         }
      }
      a.Mult(x, y);
      kron.Mult(x_int, y_int);

      for (int j = 0; j < iy; j++)
      {
         for (int i = 0; i < ix; i++)
         {
            const int full = (i + 1) + px*(j + 1);
            y_int(i + ix*j) -= y(lex[full]);
         }
      }
      REQUIRE(y_int.Normlinf() < 1e-10);
   }
}