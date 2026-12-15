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

#include "fem/bilinearform.hpp"
#include "fem/kronecker_bilinearform.hpp"
#include "mfem.hpp"

#include <memory>

using namespace mfem;

int main(int argc, char *argv[])
{
   const char *mesh_file = "";
   int dim = 2;
   int n = 16;
   int order = 2;
   int ref_levels = 0;

   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh",
                  "Optional axis-aligned mesh file (defaults to Cartesian).");
   args.AddOption(&dim, "-d", "--dim",
                  "Cartesian mesh dimension (1, 2, or 3).");
   args.AddOption(&n, "-n", "--nx",
                  "Elements per axis for the generated Cartesian grid.");
   args.AddOption(&order, "-o", "--order",
                  "H1 polynomial order (for Cartesian grids).");
   args.AddOption(&ref_levels, "-r", "--ref-levels",
                  "Number of uniform refinement levels.");
   args.Parse();
   if (!args.Good())
   {
      args.PrintUsage(mfem::out);
      return 1;
   }
   args.PrintOptions(mfem::out);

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
         mesh = Mesh::MakeCartesian1D(n, 1.0);
      }
      else if (dim == 2)
      {
         mesh = Mesh::MakeCartesian2D(n, n, Element::QUADRILATERAL,
                                      false, 1.0, 1.0);
      }
      else
      {
         mesh = Mesh::MakeCartesian3D(n, n, n, Element::HEXAHEDRON,
                                      1.0, 1.0, 1.0);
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
      fec = std::make_unique<NURBSFECollection>();
   }
   else
   {
      fec = std::make_unique<H1_FECollection>(order, mesh.Dimension());
   }
   FiniteElementSpace fespace(&mesh, fec.get());

   Array<int> ess_bdr(mesh.bdr_attributes.Max());
   ess_bdr = 1;
   Array<int> ess_tdof_list;
   fespace.GetEssentialTrueDofs(ess_bdr, ess_tdof_list);

   // 3. Assemble RHS (-Delta u = 1) and Kronecker bilinear form.
   ConstantCoefficient one(1.0);
   LinearForm b(&fespace);
   b.AddDomainIntegrator(new DomainLFIntegrator(one));
   b.Assemble();

   GridFunction x(&fespace);
   x = 0.0;

   BilinearForm a(&fespace);
   a.SetAssemblyLevel(AssemblyLevel::KRONECKER);
   a.AddDomainIntegrator(new DiffusionIntegrator(one));
   a.Assemble();

   OperatorHandle A;
   Vector B, X;
   a.FormLinearSystem(ess_tdof_list, x, b, A, X, B);

   // 4. Solve with unpreconditioned CG and recover the grid function.
   CGSolver cg;
   cg.SetRelTol(1e-10);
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
