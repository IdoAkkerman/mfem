#include "adaptive_orchestration.hpp"

#include <cmath>
#include <iostream>
#include <string>

namespace
{

   // Thresholds (heuristics)
   constexpr int kN = 24;               // elements per side -> (kN+1)^2 fixed DOFs
   constexpr int kCycles = 8;
   constexpr double kMinStart = 1e-3;   // uniform mesh must be inadequate
   constexpr double kInterpDrop = 1.5;  // interpolation error must drop by this factor
   constexpr double kL2Drop = 1.2;      // solution error must drop by this factor
   constexpr double kEqDrop = 1.2;      // equidistribution cv must drop by this factor
   constexpr double kTol = 1e-10;

   int g_pass = 0, g_fail = 0;

   void Check(bool ok, const std::string &name)
   {
      (ok ? g_pass : g_fail)++;
      std::cout << (ok ? "[PASS] " : "[FAIL] ") << name << "\n";
   }

   void Section(const std::string &t) { std::cout << "\n== " << t << " ==\n"; }

   orch::Config TestConfig(bool export_visit)
   {
      orch::Config c;
      c.n = kN;
      c.alpha = 300.0; c.cx = 0.37; c.cy = 0.58;
      c.max_cycles = kCycles;
      c.export_visit = export_visit;
      c.csv_path = "";
      return c;
   }

   // Computing Helpers
   double MinDetJ(mfem::Mesh &m)
   {
      double mn = std::numeric_limits<double>::infinity();
      for (int e = 0; e < m.GetNE(); e++)
      {
         mfem::ElementTransformation *T = m.GetElementTransformation(e);
         const mfem::IntegrationRule &ir = mfem::IntRules.Get(m.GetElementBaseGeometry(e), 3);
         for (int q = 0; q < ir.GetNPoints(); q++)
         {
            T->SetIntPoint(&ir.IntPoint(q));
            mn = std::min(mn, T->Weight());
         }
      }
      return mn;
   }

   double TotalArea(mfem::Mesh &m)
   {
      double a = 0.0;
      for (int e = 0; e < m.GetNE(); e++) { a += m.GetElementVolume(e); }
      return a;
   }

   // Nodes that were on a boundary in the reference mesh must still be on it
   bool BoundaryFixed(mfem::Mesh &m, const mfem::Vector &ref)
   {
      const mfem::Vector cur = orch::detail::Nodes(m);
      const mfem::FiniteElementSpace *nf = m.GetNodalFESpace();
      for (int i = 0; i < nf->GetNDofs(); i++)
      {
         const int ix = nf->DofToVDof(i, 0), iy = nf->DofToVDof(i, 1);
         const bool on_x = ref(ix) < 1e-12 || ref(ix) > 1.0 - 1e-12;
         const bool on_y = ref(iy) < 1e-12 || ref(iy) > 1.0 - 1e-12;
         if (on_x && std::fabs(cur(ix) - ref(ix)) > 1e-10) { return false; }
         if (on_y && std::fabs(cur(iy) - ref(iy)) > 1e-10) { return false; }
      }
      return true;
   }

   void TestValidateMesh()
   {
      Section("ValidateMesh (mesh validity)");
      mfem::Mesh m = mfem::Mesh::MakeCartesian2D(kN, kN, mfem::Element::TRIANGLE, true, 1.0, 1.0);
      m.SetCurvature(1, false, 2, mfem::Ordering::byVDIM);
      const mfem::Vector x0 = orch::detail::Nodes(m);

      // Move the node closest to the centre far outside the domain: the triangles flip.
      mfem::Vector bad = x0;
      const mfem::FiniteElementSpace *nf = m.GetNodalFESpace();
      int ic = 0; double best = 1e300;
      for (int i = 0; i < nf->GetNDofs(); i++)
      {
         const double d = std::hypot(x0(nf->DofToVDof(i, 0)) - 0.5, x0(nf->DofToVDof(i, 1)) - 0.5);
         if (d < best) { best = d; ic = i; }
      }
      bad(nf->DofToVDof(ic, 0)) = 1.6;
      bad(nf->DofToVDof(ic, 1)) = 1.6;

      Check(adaptivity::ValidateMesh(m, x0), "accepts the undeformed mesh");
      Check(!adaptivity::ValidateMesh(m, bad), "rejects a tangled mesh");
      mfem::Mesh tmp(m);
      tmp.SetNodes(bad);
      Check(MinDetJ(tmp) <= 0.0, "independent detJ oracle agrees the mesh is tangled");
   }

   void TestAdaptiveRun(bool export_visit, double &final_l2)
   {
      Section("Full r-adaptivity loop: steep Gaussian, fixed DOFs");
      orch::Config cfg = TestConfig(export_visit);
      orch::Simulation simulation(cfg);
      const mfem::Vector x_ref0 = orch::detail::Nodes(simulation.ref_mesh);

      const orch::Result res = simulation.Run();
      orch::PrintHistory(res);
      orch::PrintSummary(res);

      Check(res.Ok(), "run completes cleanly (status: " + res.status + ")");
      Check(res.failures.empty(), "no component check failed");
      if (res.history.size() < 2) { Check(false, "at least two cycles recorded"); return; }
      const orch::Record &a = res.history.front();
      const orch::Record &b = res.history.back();

      // Fixed DOFs and mesh validity for every cycle
      bool dofs_ok = true, valid_ok = true;
      for (const orch::Record &r : res.history)
      {
         dofs_ok  = dofs_ok  && r.ndofs == (kN + 1) * (kN + 1);
         valid_ok = valid_ok && r.min_detj > 0.0 && std::fabs(r.area - 1.0) < kTol;
      }
      Check(dofs_ok, "DOF count fixed in every cycle");
      Check(valid_ok, "every cycle: detJ > 0 and total area = 1");

      // Final mesh
      Check(MinDetJ(simulation.mesh) > 0.0, "final mesh: detJ > 0 (independent oracle)");
      Check(std::fabs(TotalArea(simulation.mesh) - 1.0) < kTol, "final mesh: total area = 1");
      Check(adaptivity::ValidateMesh(simulation.mesh, orch::detail::Nodes(simulation.mesh)), "final mesh accepted by ValidateMesh");
      Check(BoundaryFixed(simulation.mesh, x_ref0), "final mesh: boundary nodes stay on the boundary");
      Check(orch::detail::MaxAbsDiff(orch::detail::Nodes(simulation.ref_mesh), x_ref0) == 0.0, "reference mesh never moved");

      // The recorded error must match a recomputation on the final state
      final_l2 = simulation.u.ComputeL2Error(simulation.exact_c, simulation.irs);
      Check(std::fabs(final_l2 - b.l2) <= 1e-8 * b.l2, "recorded final L2 error matches recomputation");

      // Quality of the adaptation (the feature is steep, so the uniform mesh must be poor)
      Check(a.interp_l2 > kMinStart, "uniform mesh is inadequate (test is meaningful)");
      Check(b.interp_l2 * kInterpDrop <= a.interp_l2, "interpolation error reduced by the required factor");
      Check(b.l2 * kL2Drop <= a.l2, "solution L2 error reduced by the required factor");
      Check(b.eq_cv * kEqDrop <= a.eq_cv, "monitor equidistribution (cv) improved");
   }

   void TestReproducible(double reference_l2)
   {
      Section("Reproducibility");
      orch::Config cfg = TestConfig(false);
      cfg.log_loop = cfg.log_solve = cfg.log_monitor = cfg.log_mesh = cfg.log_checks = false;
      orch::Simulation simulation(cfg);
      const orch::Result res = simulation.Run();
      Check(!res.history.empty() &&
            std::fabs(res.history.back().l2 - reference_l2) <= 1e-12 * reference_l2,
            "second run gives the same final L2 error");
   }

   }

   int main(int argc, char *argv[])
   {
      bool export_visit = false;
      for (int i = 1; i < argc; i++)
      {
         if (std::string(argv[i]) == "--export") { export_visit = true; }   // VisIt output
      }

      TestValidateMesh();
      double final_l2 = 0.0;
      TestAdaptiveRun(export_visit, final_l2);
      TestReproducible(final_l2);

      std::cout << "\nPASS: " << g_pass << "   FAIL: " << g_fail << "\n";
      return g_fail == 0 ? 0 : 1;
}
