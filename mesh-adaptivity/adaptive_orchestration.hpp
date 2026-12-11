#include "mfem.hpp"
#include "mesh_utils.hpp"
#include "mmpde.hpp"
#include "monitor.hpp"
#include "poisson.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace orch
{
   // CONFIGURATION
   struct Config
   {
      // Mesh Configuration: unit square of triangles with fixed DOFs (r-adaptivity)
      int n = 24;            // elements per side
      double sx = 1.0;       // size of domain along x
      double sy = 1.0;
      int order = 1;         // FE order of u

      // Problem Parameters: u = exp(-alpha |x-c|^2),  -div(kappa grad u) = f
      double alpha = 300.0;     // feature steepness
      double cx = 0.37;         // center of feature
      double cy = 0.58;
      double kappa = 1.0;

      adaptivity::MonitorOptions monitor_options;

      // Loop Configuration
      int max_cycles = 10;       // maximum for the solve cycles
      double move_tol = 1e-3;    // used in displacement < move_tol where it stops if met
      double omega0 = 1.0;       // initial MMPDE displacement factor
      double shrink = 0.5;       // step factor after each rejected candidate
      int max_shrinks = 8;       // give up after this many rejections

      // Tolerance Checks
      double min_detj = 1e-12;         // det J must exceed this at all quadrature points
      double dirichlet_tol = 1e-8;     // max |u - g| on the boundary
      double area_tol = 1e-10;         // relative error of total area
      int quad_order = 4;              // mesh integrals (detJ, area, equidistribution)
      int err_quad_order = 10;         // error norms (steep feature needs high order)

      // SetLogs Loggers
      bool log_loop = true, log_solve = true, log_monitor = true, log_mesh = true, log_checks = true;

      // Output
      bool export_visit = true;                          // enables VisIt (ExportResults)
      std::string csv_path = "adaptivity_history.csv";
   };

   // Utility for setting the loggers in a Config object using specs
   // "all" to activate all, "none" to deactive all or a list in order "loop,solve,monitor,mesh,checks"
   inline void SetLogs(Config &c, const std::string &spec)
   {
      const bool all = spec.find("all") != std::string::npos;
      auto on = [&](const char *name) { return all || spec.find(name) != std::string::npos; };
      c.log_loop = on("loop");
      c.log_solve = on("solve");
      c.log_monitor = on("monitor");
      c.log_mesh = on("mesh");
      c.log_checks = on("checks");
   }

   // Initial checks 
   inline bool IsValid(const Config &c, std::string &reason)
   {
      if (c.n < 1 || c.sx <= 0.0 || c.sy <= 0.0) { reason = "n, sx, sy must be positive"; return false; }
      if (c.order < 1) { reason = "order must be >= 1"; return false; }
      if (c.alpha <= 0.0 || c.kappa <= 0.0) { reason = "alpha, kappa must be > 0"; return false; }
      if (!std::isfinite(c.monitor_options.alpha) || c.monitor_options.alpha < 0.0)
      { reason = "monitor-alpha must be finite and nonnegative"; return false; }
      if (c.cx <= 0.0 || c.cx >= c.sx || c.cy <= 0.0 || c.cy >= c.sy) { reason = "feature centre must be inside the domain"; return false; }
      if (c.max_cycles < 0 || c.move_tol < 0.0) { reason = "max_cycles, move_tol must be >= 0"; return false; }
      if (c.omega0 <= 0.0 || c.omega0 > 1.0) { reason = "omega0 must be in (0,1]"; return false; }
      if (c.shrink <= 0.0 || c.shrink >= 1.0) { reason = "shrink must be in (0,1)"; return false; }
      if (c.quad_order < 1 || c.err_quad_order < 1) { reason = "quadrature orders must be >= 1"; return false; }
      return true;
   }

   // RESULTS
   struct Record
   {
      int cycle = 0, ndofs = 0;
      double l2 = 0.0, interp_l2 = 0.0;   // solution error, interpolation error of exact u
      double eq_cv = 0.0;                 // equidistribution: cv of monitor mass per element
      double min_detj = 0.0, area = 0.0;  // mesh validity
      double omega = 0.0, rel_disp = 0.0; // applied MMPDE step
      std::string note;
   };

   struct Result
   {
      std::string status = "NotRun";      // 'Converged', 'Max Cycles' or 'Failed: <reason>'
      std::vector<Record> history;        // history.back() = state of the final solution
      std::vector<std::string> failures;  // failed component checks

      bool Ok() const
      {
         return (status == "Converged" || status == "Max Cycles") && failures.empty();
      }
   };

   // HELPER FUNCTIONS
   inline std::ostream &Out(bool on) // logs to standard output with switch
   {
      static std::ostream nul(nullptr);
      return on ? std::cout : nul;
   }

   inline std::string Sci(double v) // wrapper for converting notation if needed
   { std::ostringstream s; s << std::scientific << std::setprecision(3) << v; return s.str(); }

   inline std::string Fix(double v, int p = 4)
   { std::ostringstream s; s << std::fixed << std::setprecision(p) << v; return s.str(); }

   namespace detail // helps inspect the state of the MFEM mesh
   {
      constexpr double kBdrTol = 1e-12; // tolerance for whether a node is on the domain boundary

      inline bool Finite(const mfem::Vector &v) // checks for numerical infinity errors
      {
         for (int i = 0; i < v.Size(); i++) { if (!std::isfinite(v(i))) { return false; } }
         return true;
      }

      inline mfem::Vector Nodes(mfem::Mesh &m) // retrieves mesh state as a snapshot
      { mfem::Vector v; m.GetNodes(v); return v; }

      inline double MaxAbsDiff(const mfem::Vector &a, const mfem::Vector &b)
      {
         if (a.Size() != b.Size()) { return std::numeric_limits<double>::infinity(); }
         double m = 0.0;
         for (int i = 0; i < a.Size(); i++) { m = std::max(m, std::fabs(a(i) - b(i))); }
         return m;
      }

      // Minimum Jacobian determinant over all quadrature points and total area
      inline void MeshGeometry(mfem::Mesh &m, int qo, double &min_detj, double &area)
      {
         min_detj = std::numeric_limits<double>::infinity();
         area = 0.0;
         for (int e = 0; e < m.GetNE(); e++)
         {
            mfem::ElementTransformation *T = m.GetElementTransformation(e);
            const mfem::IntegrationRule &ir = mfem::IntRules.Get(m.GetElementBaseGeometry(e), qo);
            for (int k = 0; k < ir.GetNPoints(); k++)
            {
               const mfem::IntegrationPoint &ip = ir.IntPoint(k);
               T->SetIntPoint(&ip);
               const double w = T->Weight();
               min_detj = std::min(min_detj, w);
               area += ip.weight * w;
            }
         }
      }

      // Measures the quality of r-adaptivity (equidistribution: 0.0 is optimal)
      // Uses the coefficient of variation of the monitor mass over elements
      inline double EquiCv(mfem::Mesh &m, const mfem::GridFunction &mon, int qo)
      {
         mfem::GridFunctionCoefficient mc(&mon);
         const int ne = m.GetNE();
         std::vector<double> mass(ne, 0.0);
         for (int e = 0; e < ne; e++)
         {
            mfem::ElementTransformation *T = m.GetElementTransformation(e);
            const mfem::IntegrationRule &ir = mfem::IntRules.Get(m.GetElementBaseGeometry(e), qo);
            for (int k = 0; k < ir.GetNPoints(); k++)
            {
               const mfem::IntegrationPoint &ip = ir.IntPoint(k);
               T->SetIntPoint(&ip);
               mass[e] += ip.weight * T->Weight() * mc.Eval(*T, ip);
            }
         }
         double mean = 0.0, var = 0.0;
         for (double v : mass) { mean += v; }
         mean /= std::max(ne, 1);
         for (double v : mass) { var += (v - mean) * (v - mean); }
         var /= std::max(ne, 1);
         return (mean > 0.0) ? std::sqrt(var) / mean : std::numeric_limits<double>::infinity();
      }
   }

   // PROBLEM
   struct Gauss
   {
      double a, cx, cy, k;
      double r2(const mfem::Vector &x) const
      { return (x(0) - cx) * (x(0) - cx) + (x(1) - cy) * (x(1) - cy); }
      double u(const mfem::Vector &x) const { return std::exp(-a * r2(x)); }
      double f(const mfem::Vector &x) const { return k * (4.0 * a - 4.0 * a * a * r2(x)) * u(x); }
      void grad(const mfem::Vector &x, mfem::Vector &g) const
      {
         g.SetSize(2);
         const double v = u(x);
         g(0) = -2.0 * a * (x(0) - cx) * v;
         g(1) = -2.0 * a * (x(1) - cy) * v;
      }
   };

   // SIMULATION DRIVER
   // Note that the members are public so these can be inspected
   class Simulation
   {
   public:
      explicit Simulation(const Config &c)
         : cfg(c),
         gs{c.alpha, c.cx, c.cy, c.kappa},
         mesh(MakeMesh(c)),
         ref_mesh(mesh),
         fec(c.order, 2),
         fes(&mesh, &fec),
         u(&fes),
         mon_fec(1, 2),
         mon_fes(&mesh, &mon_fec),
         monitor(&mon_fes),
         f_c([p = gs](const mfem::Vector &x) { return p.f(x); }),
         g_c([p = gs](const mfem::Vector &x) { return p.u(x); }),
         exact_c([p = gs](const mfem::Vector &x) { return p.u(x); }),
         grad_c(2, [p = gs](const mfem::Vector &x, mfem::Vector &g) { p.grad(x, g); }),
         kappa_c(c.kappa)
      {
         u = 0.0;
         monitor = 1.0;
         for (int g = 0; g < mfem::Geometry::NumGeom; g++)
         { irs[g] = &mfem::IntRules.Get(g, c.err_quad_order); }

         // The boundary conditions of the reference mesh are kept fixed
         ref_nodes = detail::Nodes(ref_mesh);
         const mfem::FiniteElementSpace *nf = ref_mesh.GetNodalFESpace();
         const int nd = nf->GetNDofs();
         fix_x.assign(nd, 0);
         fix_y.assign(nd, 0);
         for (int i = 0; i < nd; i++)
         {
            const double x = ref_nodes(nf->DofToVDof(i, 0));
            const double y = ref_nodes(nf->DofToVDof(i, 1));
            fix_x[i] = (x < detail::kBdrTol || x > c.sx - detail::kBdrTol);
            fix_y[i] = (y < detail::kBdrTol || y > c.sy - detail::kBdrTol);
         }
      }

      Simulation(const Simulation&) = delete;
      Simulation &operator=(const Simulation&) = delete;

      // ORCHESTRATION
      Result Run()
      {
         Result res;
         fails_.clear();
         auto stop = [&](const std::string &status)
         { res.status = status; res.failures = fails_; return res; };

         for (int cycle = 0; cycle <= cfg.max_cycles; cycle++)
         {
            res.history.push_back(Record());
            Record &r = res.history.back();
            r.cycle = cycle;
            std::string reason;
            Out(cfg.log_loop) << "--- cycle " << cycle << " ---\n";

            if (!SolveStage(r, reason)) { return stop("Failed: solve (" + reason + ")"); }
            MeasureStage(r);
            if (!MonitorStage(r, reason)) { return stop("Failed: monitor (" + reason + ")"); }
            if (cfg.export_visit) { adaptivity::ExportResults(mesh, u, cycle); }
            if (cycle == cfg.max_cycles) { return stop("Max Cycles"); }

            const std::string step = MoveStage(r);
            if (step == "converged") { return stop("Converged"); }
            if (step != "moved") { return stop("Failed: " + step); }
         }
         return stop("Max Cycles");
      }

      // DATA
      Config                          cfg;
      Gauss                           gs;
      mfem::Mesh                      mesh;          // moving physical mesh
      mfem::Mesh                      ref_mesh;      // fixed reference mesh
      mfem::H1_FECollection           fec;
      mfem::FiniteElementSpace        fes;
      mfem::GridFunction              u;
      mfem::H1_FECollection           mon_fec;
      mfem::FiniteElementSpace        mon_fes;
      mfem::GridFunction              monitor;
      mfem::FunctionCoefficient       f_c, g_c, exact_c;
      mfem::VectorFunctionCoefficient grad_c;
      mfem::ConstantCoefficient       kappa_c;
      const mfem::IntegrationRule    *irs[mfem::Geometry::NumGeom];
      mfem::Vector                    ref_nodes;
      std::vector<char>               fix_x, fix_y;

   private:
      static mfem::Mesh MakeMesh(const Config &c)
      {
         mfem::Mesh m = mfem::Mesh::MakeCartesian2D(c.n, c.n, mfem::Element::TRIANGLE, true, c.sx, c.sy);
         m.SetCurvature(1, false, 2, mfem::Ordering::byVDIM);
         return m;
      }

      // Check: a failed check is recorded and logged if checks are on.
      void Check(bool ok, const std::string &what)
      {
         if (ok) { return; }
         fails_.push_back("cycle " + std::to_string(current_) + ": " + what);
         Out(cfg.log_checks) << "CHECK FAILED: " << fails_.back() << "\n";
      }

      bool BoundaryOk()
      {
         const mfem::Vector cur = detail::Nodes(mesh);
         const mfem::FiniteElementSpace *nf = mesh.GetNodalFESpace();
         for (int i = 0; i < nf->GetNDofs(); i++)
         {
            const int ix = nf->DofToVDof(i, 0), iy = nf->DofToVDof(i, 1);
            if (fix_x[i] && std::fabs(cur(ix) - ref_nodes(ix)) > 1e-10) { return false; }
            if (fix_y[i] && std::fabs(cur(iy) - ref_nodes(iy)) > 1e-10) { return false; }
         }
         return true;
      }

      // Stage 1: solve (poisson.hpp)
      bool SolveStage(Record &r, std::string &reason)
      {
         current_ = r.cycle;
         r.ndofs = fes.GetTrueVSize();
         u = 0.0;
         if (!adaptivity::SolvePoisson(mesh, f_c, g_c, kappa_c, u))
         { reason = "linear solver did not converge"; return false; }
         if (!detail::Finite(u)) { reason = "non-finite solution"; return false; }

         // Dirichlet check: compare with g on the boundary DOFs
         mfem::GridFunction gb(&fes);
         gb = 0.0;
         mfem::Array<int> ess(mesh.bdr_attributes.Max());
         ess = 1;
         gb.ProjectBdrCoefficient(g_c, ess);
         mfem::Array<int> bdr;
         fes.GetBoundaryTrueDofs(bdr);
         double e = 0.0;
         for (int k = 0; k < bdr.Size(); k++) { e = std::max(e, std::fabs(u(bdr[k]) - gb(bdr[k]))); }
         Check(e <= cfg.dirichlet_tol, "Dirichlet BC violated, max|u-g| = " + Sci(e));

         Out(cfg.log_solve) << "solved on " << r.ndofs << " DOFs, max|u-g|_bdr = " << Sci(e) << "\n";
         return true;
      }

      // Stage 2: errors and mesh validity of the mesh
      void MeasureStage(Record &r)
      {
         r.l2 = u.ComputeL2Error(exact_c, irs);
         mfem::GridFunction ui(&fes);
         ui.ProjectCoefficient(exact_c);
         r.interp_l2 = ui.ComputeL2Error(exact_c, irs);

         detail::MeshGeometry(mesh, cfg.quad_order, r.min_detj, r.area);
         Check(r.min_detj > cfg.min_detj, "min detJ = " + Sci(r.min_detj) + " (tangled mesh)");
         Check(std::fabs(r.area - cfg.sx * cfg.sy) <= cfg.area_tol * cfg.sx * cfg.sy, "total area " + Sci(r.area) + " != domain area");
         Check(BoundaryOk(), "boundary node left the boundary");

         Out(cfg.log_solve) << "L2 = " << Sci(r.l2) << ", interpolation L2 = " << Sci(r.interp_l2) << "\n";
         Out(cfg.log_mesh)  << "min detJ = " << Sci(r.min_detj) << ", area = " << Fix(r.area, 10) << "\n";
      }

      // Stage 3: monitor (monitor.hpp) and its equidistribution on the current mesh
      bool MonitorStage(Record &r, std::string &reason)
      {
         const mfem::Vector before = detail::Nodes(mesh);
         mfem::Coefficient *exact = cfg.monitor_options.type == adaptivity::MonitorType::ExactError
                                    ? &exact_c : nullptr;
         adaptivity::ComputeMonitor(mesh, u, monitor, cfg.monitor_options, exact);
         Check(detail::MaxAbsDiff(detail::Nodes(mesh), before) == 0.0, "ComputeMonitor moved the mesh");
         if (!detail::Finite(monitor) || monitor.Min() <= 0.0)
         { reason = "monitor not finite or not positive"; return false; }

         r.eq_cv = detail::EquiCv(mesh, monitor, cfg.quad_order);
         Out(cfg.log_monitor) << "range [" << Sci(monitor.Min()) << ", " << Sci(monitor.Max()) << "], equidistribution cv = " << Sci(r.eq_cv) << "\n";
         return true;
      }

      // Coordinates that are fixed (i.e. do not move)
      void SnapBoundary(mfem::Vector &d)
      {
         const mfem::FiniteElementSpace *nf = mesh.GetNodalFESpace();
         for (int i = 0; i < nf->GetNDofs(); i++)
         {
            if (fix_x[i]) { d(nf->DofToVDof(i, 0)) = 0.0; }
            if (fix_y[i]) { d(nf->DofToVDof(i, 1)) = 0.0; }
         }
      }

      // Validity check
      bool OracleOk(const mfem::Vector &trial)
      {
         mfem::Mesh tmp(mesh);
         tmp.SetNodes(trial);
         double d = 0.0, a = 0.0;
         detail::MeshGeometry(tmp, cfg.quad_order, d, a);
         return d > cfg.min_detj;
      }

      // Stage 4: proposed MMPDE -> sanitise -> relax until valid -> update -> post-check
      // Returns "moved", "converged", or "failed: <reason>".
      std::string MoveStage(Record &r)
      {
         const mfem::Vector old_nodes = detail::Nodes(mesh);
         mfem::Vector proposal(old_nodes.Size());
         proposal = 0.0;
         if (!adaptivity::ComputeNewNodes(mesh, ref_mesh, monitor, proposal))
         { return "failed: ComputeNewNodes returned false"; }
         if (proposal.Size() != old_nodes.Size() || !detail::Finite(proposal))
         { return "failed: MMPDE output has wrong size or non-finite values"; }
         Check(detail::MaxAbsDiff(detail::Nodes(mesh), old_nodes) == 0.0, "ComputeNewNodes modified the physical mesh");
         Check(detail::MaxAbsDiff(detail::Nodes(ref_mesh), ref_nodes) == 0.0, "ComputeNewNodes modified the reference mesh");

         mfem::Vector delta(old_nodes.Size());
         delta.SetSize(proposal.Size());
         for (int i = 0; i < proposal.Size(); ++i) delta[i] = proposal[i] - old_nodes[i];
         SnapBoundary(delta);

         // Convergence is based on what is proposed
         const double on = std::max(old_nodes.Norml2(), 1e-300);
         if (delta.Norml2() / on < cfg.move_tol)
         { r.note = "converged"; return "converged"; }

         mfem::Vector trial(old_nodes.Size());
         double omega = cfg.omega0;
         bool accepted = false;
         for (int k = 0; k <= cfg.max_shrinks; k++)
         {
            trial.SetSize(old_nodes.Size());
            for (int i = 0; i < old_nodes.Size(); ++i) trial[i] = old_nodes[i] + omega * delta[i];
            if (adaptivity::ValidateMesh(mesh, trial) && OracleOk(trial))
            { accepted = true; break; }
            Out(cfg.log_mesh) << "step omega=" << Fix(omega, 4) << " rejected\n";
            omega *= cfg.shrink;
         }
         if (!accepted) { return "failed: no valid step within max_shrinks"; }

         if (!adaptivity::UpdateMesh(mesh, trial)) { return "failed: UpdateMesh returned false"; }

         // Post-check: the mesh must be exactly the requested one and still valid
         double min_detj = 0.0, area = 0.0;
         detail::MeshGeometry(mesh, cfg.quad_order, min_detj, area);
         const bool nodes_ok = detail::MaxAbsDiff(detail::Nodes(mesh), trial) <= 1e-10 * (1.0 + trial.Normlinf());
         if (!nodes_ok || !(min_detj > cfg.min_detj))
         {
            mesh.SetNodes(old_nodes); // roll back if needed
            return "failed: post-update check, rolled back";
         }

         r.omega = omega;
         mfem::Vector applied(delta);
         applied *= omega;
         r.rel_disp = applied.Norml2() / on;
         r.note = (omega < cfg.omega0) ? "relaxed" : "";
         Out(cfg.log_mesh) << "moved: omega=" << Fix(omega, 4) << ", rel displacement=" << Sci(r.rel_disp) << "\n";
         return "moved";
      }

      std::vector<std::string> fails_;
      int current_ = 0;
   };

   // STATE REPORT
   inline void PrintHistory(const Result &res)
   {
      std::cout << "\n cyc dofs - L2 err - interp L2 - eq cv - min detJ - area - omega - rel disp - note\n";
      for (const Record &r : res.history)
      {
         std::cout << std::setw(4) << r.cycle << std::setw(7) << r.ndofs << "  "
            << Sci(r.l2) << "  " << Sci(r.interp_l2) << "  " << Sci(r.eq_cv) << "  "
            << Sci(r.min_detj) << "  " << Fix(r.area, 6) << "  " << Fix(r.omega, 3) << "  "
            << Sci(r.rel_disp) << "  " << r.note << "\n";
      }
   }

   inline void PrintSummary(const Result &res)
   {
      std::cout << "\nStatus: " << res.status << "\n";
      if (res.history.size() >= 2)
      {
         const Record &a = res.history.front(), &b = res.history.back();
         std::cout << "L2 error: " << Sci(a.l2) << " -> " << Sci(b.l2) << "\n"
            << "Interpolation error: " << Sci(a.interp_l2) << " -> " << Sci(b.interp_l2) << "\n"
            << "Equidistribution cv: " << Sci(a.eq_cv) << " -> " << Sci(b.eq_cv) << "\n";
      }
      std::cout << "Failed component checks: " << res.failures.size() << "\n";
      for (const std::string &f : res.failures) { std::cout << "  - " << f << "\n"; }
   }

   inline void WriteCsv(const std::string &path, const Result &res)
   {
      std::ofstream f(path);
      if (!f) { std::cerr << "cannot write " << path << "\n"; return; }
      f << std::setprecision(10)
      << "cycle,ndofs,l2,interp_l2,eq_cv,min_detj,area,omega,rel_disp,note\n";
      for (const Record &r : res.history)
      {
         f << r.cycle << ',' << r.ndofs << ',' << r.l2 << ',' << r.interp_l2 << ',' << r.eq_cv << ','
         << r.min_detj << ',' << r.area << ',' << r.omega << ',' << r.rel_disp << ",\"" << r.note << "\"\n";
      }
   }

}
