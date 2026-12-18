
#include "mfem.hpp"
#include "indicator.hpp"
#include "mover.hpp"
#include "output.hpp"
#include "params.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

using namespace mfem;
using namespace adaptivity;

namespace {

// Model problem: -div(kappa grad u) = f, u = g on the boundary.
// Returns the discrete energy J_h = 1/2 a(u,u) - l(u).
double SolveModelProblem(FiniteElementSpace &fes, const Params &p, GridFunction &u) {
   Mesh &mesh = *fes.GetMesh();

   Array<int> ess_bdr(mesh.bdr_attributes.Max());
   ess_bdr = 1;

   Array<int> ess_tdof;
   fes.GetEssentialTrueDofs(ess_bdr, ess_tdof);

   ConstantCoefficient f(p.source), g(p.dirichlet), kappa(p.diffusivity);

   u = 0.0;
   u.ProjectBdrCoefficient(g, ess_bdr);

   LinearForm b(&fes);
   b.AddDomainIntegrator(new DomainLFIntegrator(f));
   b.Assemble();

   BilinearForm a(&fes);
   a.AddDomainIntegrator(new DiffusionIntegrator(kappa));
   a.Assemble();

   OperatorPtr A;
   Vector B, X;

   a.FormLinearSystem(ess_tdof, u, b, A, X, B);

   GSSmoother M(*A.As<SparseMatrix>());
   PCG(*A, M, B, X, 0, 5000, 1e-12, 0.0);

   a.RecoverFEMSolution(X, b, u);

   return 0.5 * a.InnerProduct(u, u) - (b * u);
}

double AreaRatio(Mesh &mesh) {
   double lo = std::numeric_limits<double>::infinity();
   double hi = 0.0;

   for (int i = 0; i < mesh.GetNE(); i++) {
      lo = std::min(lo, mesh.GetElementVolume(i));
      hi = std::max(hi, mesh.GetElementVolume(i));
   }

   return hi / lo;
}

void Usage() {
   std::cout << "usage: main_le [-p params.txt] [-m mesh] [-r refinements] " << "[-n max_iterations] [-o output_prefix]\n" << "precedence: defaults < params file < command line\n";
}

}

int main(int argc, char *argv[]) {
   Params p;

   // 1. Parameter file (if any), 2. command-line overrides.
   for (int i = 1; i + 1 < argc; i++) {
      const std::string a = argv[i];

      if (a == "-p" || a == "--params") {
         std::string err;

         if (!LoadParams(argv[i + 1], p, err)) {
            std::cerr << "error: " << err << "\n";
            return 1;
         }
      }
   }

   for (int i = 1; i < argc; i++) {
      const std::string a = argv[i];

      auto next = [&]() -> const char * {
         if (i + 1 >= argc) {
            std::cerr << "error: missing value for " << a << "\n";
            std::exit(1);
         }

         return argv[++i];
      };

      if (a == "-p" || a == "--params") {
         next();
      }
      else if (a == "-m") {
         p.mesh = next();
      }
      else if (a == "-r") {
         p.refinements = std::atoi(next());
      }
      else if (a == "-n") {
         p.max_iterations = std::atoi(next());
      }
      else if (a == "-o") {
         p.output_prefix = next();
      }
      else if (a == "-h" || a == "--help") {
         Usage();
         return 0;
      }
      else {
         std::cerr << "error: unknown option " << a << "\n";
         Usage();
         return 1;
      }
   }

   std::string err;

   if (!p.Validate(err)) {
      std::cerr << "error: " << err << "\n";
      return 1;
   }

   std::cout << "parameters:\n";
   PrintParams(std::cout, p);

   // Mesh.
   Mesh mesh(p.mesh.c_str(), 1, 1);

   for (int r = 0; r < p.refinements; r++) {
      mesh.UniformRefinement();
   }

   mesh.EnsureNodes();

   const int dim = mesh.Dimension();

   double volume = 0.0;

   for (int i = 0; i < mesh.GetNE(); i++) {
      volume += mesh.GetElementVolume(i);
   }

   const double h_mean = std::pow(volume / mesh.GetNE(), 1.0 / dim);

   // Mover, spaces, fields
   ElasticityMover mover(mesh, p.Lambda(), p.Mu());

   H1_FECollection ufec(p.solution_order, dim);
   FiniteElementSpace ufes(&mesh, &ufec);

   GridFunction &nodes = *mesh.GetNodes();

   // Scalar, same dofs as the nodes
   FiniteElementSpace sfes(&mesh, nodes.FESpace()->FEColl());

   GridFunction u(&ufes), monitor(&sfes);
   GridFunction disp(nodes.FESpace());

   const Vector ref_nodes(nodes);

   VisItOutput out(mesh, p.output_prefix, p.output_directory, p.precision);

   out.Add("u", u);
   out.Add("monitor", monitor);
   out.Add("displacement", disp);

   std::cout << "\nlambda = " << p.Lambda() << ", mu = " << p.Mu() << ", elements = " << mesh.GetNE() << ", u dofs = " << ufes.GetVSize() << "\n\n" << " it       J_h        area max/min   min detJ/ref   omega    step/h\n";

   double J_first = 0.0, J = 0.0;
   double ratio_first = AreaRatio(mesh);

   std::string reason = "iteration limit reached";

   bool finished = false;
   bool converged_or_limit = false;

   int it = 0;

   double omega = 0.0;
   double step = 0.0;

   for (;; ++it) {
      J = SolveModelProblem(ufes, p, u);

      if (it == 0) {
         J_first = J;
      }

      ComputeMonitor(u, sfes, p.adapt_strength, p.adapt_power, monitor);

      disp = nodes;
      disp -= ref_nodes;

      const bool last = finished || it >= p.max_iterations;

      std::cout
         << std::setw(3) << it
         << std::setw(14) << std::setprecision(6) << J
         << std::setw(12) << AreaRatio(mesh)
         << std::setw(14) << mover.MinDetRatio()
         << std::setw(9) << omega
         << std::setw(10) << step << "\n";

      if (it == 0 || last || (p.visit_frequency > 0 && it % p.visit_frequency == 0)) {
         out.Save(it, it);
      }

      if (last) {
         break;
      }

      // Distance to target / h
      const double dist = mover.ComputeTarget(monitor) / h_mean;

      if (dist < p.step_tol) {
         step = dist;
         omega = 0.0;

         finished = converged_or_limit = true;
         reason = "converged";
      }
      else {
         omega = mover.Apply(p.relaxation, p.min_det_ratio, p.max_backtracks);

         step = omega * dist;

         if (omega < 0.1 * p.relaxation) {
            finished = true; // Exit code 2.
            reason = "stalled: min_det_ratio guard is limiting the step";
         }
      }
   }

   std::cout
      << "\nmover: " << reason << ", " << it << " iterations\n"
      << "area ratio max/min: before = " << ratio_first
      << ", after = " << AreaRatio(mesh) << "\n"
      << "energy J_h: " << J_first << " -> " << J
      << " (relative change "
      << (J - J_first) / std::abs(J_first) << ")\n"
      << "open in VisIt: " << out.FileHint() << "\n";

   return converged_or_limit ? 0 : 2;
}
