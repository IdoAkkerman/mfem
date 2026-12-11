#include "mmpde_le.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <string>


// helper: smallest and largest element area of the mesh
void GetAreaRange(mfem::Mesh& mesh, double& min_area, double& max_area) {
   min_area = mesh.GetElementVolume(0);
   max_area = min_area;
   for (int e = 1; e < mesh.GetNE(); e++) {
      const double area = mesh.GetElementVolume(e);
      min_area = std::min(min_area, area);
      max_area = std::max(max_area, area);
   }
}

// helper: write a mesh (and optionally one scalar field) as a VisIt data collection
void SaveVisIt(mfem::Mesh& mesh, mfem::GridFunction* field, const std::string& name) {
   mfem::VisItDataCollection collection(name, &mesh);
   collection.SetPrecision(10);
   collection.SetCycle(0);
   collection.SetTime(0.0);
   if (field != nullptr) { collection.RegisterField("u", field); }
   collection.Save();
}

int main(int argc, char* argv[]) {
   // command line options
   const char* mesh_file = "../data/l-shape.mesh";
   int refinements = 4;
   int num_cycles = 5;
   double force_scale = 0.5;
   const char* prefix = "adapted";

   mfem::OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh", "2D mesh file.");
   args.AddOption(&refinements, "-r", "--refine", "Uniform refinements before adapting.");
   args.AddOption(&num_cycles, "-n", "--cycles", "Number of adaptation cycles.");
   args.AddOption(&force_scale, "-a", "--force-scale", "Monitor force amplitude, must lie in (0,1).");
   args.AddOption(&prefix, "-o", "--output", "Prefix of the output files.");
   args.Parse();
   if (!args.Good()) {
      args.PrintUsage(std::cout);
      return 1;
   }
   args.PrintOptions(std::cout);

   if (force_scale <= 0.0 || force_scale >= 1.0) {
      std::cout << "force_scale must lie in (0,1)" << std::endl;
      return 1;
   }

   // mesh
   mfem::Mesh mesh(mesh_file, 1, 1);
   if (mesh.Dimension() != 2) {
      std::cout << "only 2D meshes are supported" << std::endl;
      return 1;
   }
   for (int i = 0; i < refinements; i++) { mesh.UniformRefinement(); }

   // physical problem: -div(kappa grad u) = f, u = g on the boundary
   mfem::ConstantCoefficient f(1.0);
   mfem::ConstantCoefficient g(0.0);
   mfem::ConstantCoefficient kappa(1.0);

   // statistics and output before adapting
   double min_before = 0.0;
   double max_before = 0.0;
   GetAreaRange(mesh, min_before, max_before);
   std::cout << "elements: " << mesh.GetNE() << ", vertices: " << mesh.GetNV() << std::endl;
   SaveVisIt(mesh, nullptr, std::string(prefix) + "_initial");

   // adaptive solve (mesh is moved in place)
   mfem::Vector u_nodal;
   // both these lamé parameters will default to their formula in ComputeNewNodes when these are NaN, will be changed later with the heuristics
   double lambda = std::numeric_limits<double>::quiet_NaN();
   double mu = std::numeric_limits<double>::quiet_NaN();
   const bool fully_adapted = adaptivity::SolvePoissonAdaptive(mesh, f, g, kappa, num_cycles, force_scale, u_nodal, lambda, mu);

   // a solution is only produced if the Poisson solves themselves worked
   if (u_nodal.Size() == 0) {
      std::cout << "Poisson solve failed, no solution available" << std::endl;
      return 1;
   }
   if (!fully_adapted) {
      std::cout << "warning: adaptation stopped early, " << "the mesh and solution are still valid" << std::endl;
   }

   // statistics after adapting
   double min_after = 0.0;
   double max_after = 0.0;
   GetAreaRange(mesh, min_after, max_after);
   std::cout << std::setprecision(6) << "area ratio max/min: before = " << max_before / min_before << ", after = " << max_after / min_after << std::endl;

   // wrap the solution values in a grid function on the adapted mesh
   mfem::H1_FECollection fec(1, mesh.Dimension());
   mfem::FiniteElementSpace fes(&mesh, &fec);
   mfem::GridFunction u(&fes);
   u = u_nodal;

   // output after adapting
   SaveVisIt(mesh, &u, std::string(prefix) + "_final");
   std::cout << "open in VisIt: " << prefix << "_final.mfem_root" << std::endl;

   return fully_adapted ? 0 : 2;
}
