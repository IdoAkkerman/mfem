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
//
//               MFEM Kronecker-Product BilinearForm Miniapp
//
// Compile with: make nurbs_kronecker
//
// Sample runs:  nurbs_kronecker
//               nurbs_kronecker -d 3 -n 8 -o 2
//               nurbs_kronecker -m ../../data/square-nurbs.mesh -r 3
//               nurbs_kronecker -m ../../data/cube-nurbs.mesh -r 2 -o 2
//
// Description:  This miniapp solves the scalar Poisson problem -Delta u = 1
//               with homogeneous Dirichlet boundary conditions on an
//               axis-aligned Cartesian or single-patch NURBS mesh using
//               AssemblyLevel::KRONECKER and Conjugate Gradients.

#include "mfem.hpp"

#include <algorithm>
#include <limits>
#include <memory>

using namespace mfem;

int main(int argc, char *argv[])
{
   const char *mesh_file = "";
   int dim = 2;
   int n = 16;
   int order = -1;
   int ref_levels = 0;

   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh",
                  "Optional axis-aligned mesh file (defaults to Cartesian).");
   args.AddOption(&dim, "-d", "--dim",
                  "Cartesian mesh dimension (1, 2, or 3).");
   args.AddOption(&n, "-n", "--nx",
                  "Elements per axis for the generated Cartesian grid.");
   args.AddOption(&order, "-o", "--order",
                  "Finite element order (-1: mesh order for NURBS, "
                  "2 for H1).");
   args.AddOption(&ref_levels, "-r", "--ref-levels",
                  "Number of uniform refinement levels.");
   args.Parse();
   if (!args.Good())
   {
      args.PrintUsage(mfem::out);
      return 1;
   }
   args.PrintOptions(mfem::out);

   MFEM_VERIFY(order == -1 || order >= 1,
               "Finite element order must be -1 (default) or >= 1.");
   MFEM_VERIFY(ref_levels >= 0,
               "Number of refinement levels must be >= 0.");

   // 1. Build a straight Cartesian grid (or load an axis-aligned mesh file).
   Mesh mesh;
   if (mesh_file[0] != '\0')
   {
      mesh = Mesh(mesh_file, 1, 1);
   }
   else
   {
      MFEM_VERIFY(dim >= 1 && dim <= 3, "Dimension must be 1, 2, or 3.");
      MFEM_VERIFY(n >= 1, "Elements per axis must be >= 1.");
      if (dim == 1)
      {
         mesh = Mesh::MakeCartesian1D(n, real_t(1.0));
      }
      else if (dim == 2)
      {
         mesh = Mesh::MakeCartesian2D(n, n, Element::QUADRILATERAL,
                                      false, real_t(1.0), real_t(1.0));
      }
      else
      {
         mesh = Mesh::MakeCartesian3D(n, n, n, Element::HEXAHEDRON,
                                      real_t(1.0), real_t(1.0), real_t(1.0));
      }
   }

   for (int l = 0; l < ref_levels; ++l)
   {
      mesh.UniformRefinement();
   }

   // 2. Finite element space and homogeneous Dirichlet BCs on all boundaries.
   std::unique_ptr<FiniteElementCollection> fec;
   if (mesh.NURBSExt() != nullptr)
   {
      if (order >= 1)
      {
         fec = std::make_unique<NURBSFECollection>(order);
      }
      else
      {
         fec = std::make_unique<NURBSFECollection>();
      }
   }
   else
   {
      const int h1_order = (order >= 1) ? order : 2;
      fec = std::make_unique<H1_FECollection>(h1_order, mesh.Dimension());
   }
   FiniteElementSpace fespace(&mesh, fec.get());

   Array<int> ess_tdof_list;
   if (mesh.bdr_attributes.Size())
   {
      Array<int> ess_bdr(mesh.bdr_attributes.Max());
      ess_bdr = 1;
      fespace.GetEssentialTrueDofs(ess_bdr, ess_tdof_list);
   }

   // 3. Assemble RHS (-Delta u = 1) and Kronecker bilinear form.
   ConstantCoefficient one(real_t(1.0));
   LinearForm b(&fespace);
   b.AddDomainIntegrator(new DomainLFIntegrator(one));
   b.Assemble();

   GridFunction x(&fespace);
   x = real_t(0.0);

   BilinearForm a(&fespace);
   a.SetAssemblyLevel(AssemblyLevel::KRONECKER);
   a.AddDomainIntegrator(new DiffusionIntegrator(one));
   a.Assemble();

   OperatorHandle A;
   Vector B, X;
   a.FormLinearSystem(ess_tdof_list, x, b, A, X, B);

   // 4. Solve with unpreconditioned CG and recover the grid function.
   const real_t cg_rtol = std::max(real_t(1e-10),
                                   real_t(5e2) *
                                   std::numeric_limits<real_t>::epsilon());
   CGSolver cg;
   cg.SetRelTol(cg_rtol);
   cg.SetMaxIter(2000);
   cg.SetPrintLevel(1);
   cg.SetOperator(*A);
   cg.Mult(B, X);

   a.RecoverFEMSolution(X, b, x);

   mfem::out << "DOFs: " << fespace.GetTrueVSize()
             << ", converged: " << cg.GetConverged()
             << ", iterations: " << cg.GetNumIterations()
             << ", final norm: " << cg.GetFinalNorm()
             << ", ||x||_2: " << x.Norml2() << "\n";

   return 0;
}
