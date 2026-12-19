// miniapps/nurbs/nurbs_kronecker.cpp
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

#include "fem/kronecker_bilinearform.hpp"
#include "linalg/fastdiag.hpp"
#include "linalg/kronecker_preconditioner.hpp"
#include "report_emitter.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#if defined(__linux__) || defined(__APPLE__)
#include <sys/resource.h>
#endif

using namespace mfem;

namespace
{

using Clock = std::chrono::steady_clock;

struct BenchmarkConfig
{
   std::string mesh = "meshes/square-nurbs-distorted.mesh";
   std::string mesh_name;
   std::string problem = "const-1";
   std::string ref_strategy = "k";
   int requested_order = -1;
   int ref_levels = 0;
   std::string assembly = "legacy";
   std::string solver = "cg";
   std::string prec = "kronecker-fd";
   real_t rtol = real_t(1e-10);
   real_t atol = real_t(0.0);
   int max_iter = 2000;
   int gmres_restart = 50;
   int repeats = 1;
   bool verify = false;
   bool record_residuals = false;
   std::string out_file;
   std::string run_id;
   bool quiet = false;
};

class ResidualRecorder : public IterativeSolverMonitor
{
public:
   std::vector<double> history;

   void Reset()
   {
      history.clear();
      last_it_ = -1;
   }

   void MonitorResidual(int it, real_t norm, const Vector &/*r*/,
                        bool /*final*/) override
   {
      const double val = static_cast<double>(norm);
      if (it == last_it_ && !history.empty())
      {
         history.back() = val;
      }
      else
      {
         history.push_back(val);
         last_it_ = it;
      }
   }

private:
   int last_it_ = -1;
};

double ElapsedSeconds(const Clock::time_point &start,
                      const Clock::time_point &end)
{
   const double dt = std::chrono::duration<double>(end - start).count();
   return (dt < 0.0) ? 0.0 : dt;
}

std::string DeriveMeshName(const std::string &mesh_path)
{
   const std::string::size_type sep = mesh_path.find_last_of("/\\");
   std::string name = (sep == std::string::npos)
                      ? mesh_path
                      : mesh_path.substr(sep + 1);
   const std::string::size_type dot = name.find_last_of('.');
   if (dot != std::string::npos && dot > 0)
   {
      name.erase(dot);
   }
   return name;
}

double ComputeMedian(const std::vector<double> &values)
{
   MFEM_VERIFY(!values.empty(), "Cannot compute median of an empty sequence.");
   std::vector<double> sorted(values);
   std::sort(sorted.begin(), sorted.end());
   const std::size_t n = sorted.size();
   if (n % 2 == 1)
   {
      return sorted[n / 2];
   }
   return 0.5 * (sorted[n / 2 - 1] + sorted[n / 2]);
}

std::int64_t GetPeakRssKB()
{
#if defined(__linux__) || defined(__APPLE__)
   struct rusage usage;
   if (getrusage(RUSAGE_SELF, &usage) != 0)
   {
      return 0;
   }
   const std::int64_t raw = static_cast<std::int64_t>(usage.ru_maxrss);
   if (raw < 0)
   {
      return 0;
   }
#if defined(__APPLE__)
   return raw / 1024;
#else
   return raw;
#endif
#else
   return 0;
#endif
}

#ifdef MFEM_USE_LAPACK
void ExtractFreeUnivariateFactors(const KroneckerBilinearFormExtension &kext,
                                  const FiniteElementSpace &fespace,
                                  const Array<int> &ess_tdof_list,
                                  std::vector<DenseMatrix> &K_free,
                                  std::vector<DenseMatrix> &M_free,
                                  Array<int> &full_sizes_1d,
                                  std::vector<Array<int>> &free_dofs_1d,
                                  Array<int> &tensor_to_tdof)
{
   const int dim = fespace.GetMesh()->Dimension();
   const int full_size = fespace.GetTrueVSize();
   MFEM_VERIFY(fespace.GetVSize() == full_size,
               "Kronecker-FD requires a conforming space with VSize == "
               "TrueVSize.");

   const Array<int> &lex_to_mfem = kext.GetLexToMFEM();
   MFEM_VERIFY(lex_to_mfem.Size() == full_size,
               "Kronecker lex_to_mfem size (" << lex_to_mfem.Size()
               << ") does not match TrueVSize (" << full_size << ").");

   tensor_to_tdof = lex_to_mfem;
   full_sizes_1d.SetSize(dim);

   int prod_full = 1;
   for (int d = 0; d < dim; ++d)
   {
      const DenseMatrix &Kd = kext.GetStiffness1D(d);
      const DenseMatrix &Md = kext.GetMass1D(d);
      const int nd = Kd.Height();
      MFEM_VERIFY(nd > 0 && Kd.Width() == nd &&
                  Md.Height() == nd && Md.Width() == nd,
                  "Invalid 1D Kronecker factor dimensions along axis "
                  << d << ".");
      full_sizes_1d[d] = nd;
      MFEM_VERIFY(prod_full <= full_size / nd,
                  "Product of 1D Kronecker sizes exceeds TrueVSize.");
      prod_full *= nd;
   }
   MFEM_VERIFY(prod_full == full_size,
               "Product of 1D Kronecker sizes (" << prod_full
               << ") does not match TrueVSize (" << full_size << ").");

   Array<int> is_ess_tdof(full_size);
   is_ess_tdof = 0;
   ess_tdof_list.HostRead();
   for (int i = 0; i < ess_tdof_list.Size(); ++i)
   {
      const int tdof = ess_tdof_list[i];
      MFEM_VERIFY(tdof >= 0 && tdof < full_size,
                  "Essential true DoF index out of range.");
      is_ess_tdof[tdof] = 1;
   }

   std::vector<Array<int>> is_free_1d(static_cast<std::size_t>(dim));
   for (int d = 0; d < dim; ++d)
   {
      const std::size_t du = static_cast<std::size_t>(d);
      is_free_1d[du].SetSize(full_sizes_1d[d]);
      is_free_1d[du] = 0;
   }

   Array<int> seen_tdof(full_size);
   seen_tdof = 0;
   tensor_to_tdof.HostRead();
   int free_count = 0;
   for (int t = 0; t < full_size; ++t)
   {
      const int tdof = tensor_to_tdof[t];
      MFEM_VERIFY(tdof >= 0 && tdof < full_size && seen_tdof[tdof] == 0,
                  "Invalid or non-bijective lex_to_mfem permutation.");
      seen_tdof[tdof] = 1;

      if (is_ess_tdof[tdof] == 0)
      {
         ++free_count;
         int rem = t;
         for (int d = 0; d < dim; ++d)
         {
            const int nd = full_sizes_1d[d];
            const int idx_d = rem % nd;
            rem /= nd;
            is_free_1d[static_cast<std::size_t>(d)][idx_d] = 1;
         }
      }
   }

   free_dofs_1d.resize(static_cast<std::size_t>(dim));
   int prod_free = 1;
   for (int d = 0; d < dim; ++d)
   {
      const std::size_t du = static_cast<std::size_t>(d);
      const int nd = full_sizes_1d[d];
      free_dofs_1d[du].DeleteAll();
      for (int i = 0; i < nd; ++i)
      {
         if (is_free_1d[du][i] != 0)
         {
            free_dofs_1d[du].Append(i);
         }
      }
      const int n_free_d = free_dofs_1d[du].Size();
      MFEM_VERIFY(n_free_d > 0,
                  "Kronecker-FD requires at least one free DoF along axis "
                  << d << ".");
      MFEM_VERIFY(prod_free <= free_count / n_free_d,
                  "Essential boundary conditions do not form a "
                  "tensor-product free DoF grid.");
      prod_free *= n_free_d;
   }
   MFEM_VERIFY(prod_free == free_count,
               "Essential boundary conditions do not form a "
               "tensor-product free DoF grid.");

   K_free.resize(static_cast<std::size_t>(dim));
   M_free.resize(static_cast<std::size_t>(dim));
   for (int d = 0; d < dim; ++d)
   {
      const std::size_t du = static_cast<std::size_t>(d);
      const DenseMatrix &Kd = kext.GetStiffness1D(d);
      const DenseMatrix &Md = kext.GetMass1D(d);
      const int n_free = free_dofs_1d[du].Size();

      Kd.HostRead();
      Md.HostRead();
      K_free[du].SetSize(n_free, n_free);
      M_free[du].SetSize(n_free, n_free);

      for (int j = 0; j < n_free; ++j)
      {
         const int cj = free_dofs_1d[du][j];
         for (int i = 0; i < n_free; ++i)
         {
            const int ri = free_dofs_1d[du][i];
            K_free[du](i, j) = Kd(ri, cj);
            M_free[du](i, j) = Md(ri, cj);
         }
      }
   }
}

bool IsSeparableConstantWeightNURBS(const Mesh &mesh)
{
   const int dim = mesh.Dimension();
   if (dim < 1 || dim > 3 || mesh.SpaceDimension() != dim)
   {
      return false;
   }
   const NURBSExtension *nurbs_ext = mesh.NURBSExt();
   const GridFunction *nodes = mesh.GetNodes();
   if (nurbs_ext == nullptr || nodes == nullptr ||
       nodes->FESpace() == nullptr ||
       nodes->FESpace()->GetNURBSext() == nullptr ||
       nurbs_ext->GetNP() != 1 || nurbs_ext->GetNKV() != dim)
   {
      return false;
   }

   const real_t base_tol = real_t(64) * std::numeric_limits<real_t>::epsilon();

   const NURBSExtension *weight_exts[2] =
   {
      nurbs_ext, nodes->FESpace()->GetNURBSext()
   };
   for (int e = 0; e < 2; ++e)
   {
      const Vector &w = weight_exts[e]->GetWeights();
      if (w.Size() <= 0) { return false; }
      w.HostRead();
      const real_t w0 = w(0);
      if (!std::isfinite(static_cast<double>(w0)) || w0 <= real_t(0))
      {
         return false;
      }
      const real_t wtol = base_tol * w0;
      for (int i = 1; i < w.Size(); ++i)
      {
         if (std::abs(w(i) - w0) > wtol) { return false; }
      }
   }

   const FiniteElementSpace *nodes_fes = nodes->FESpace();
   const NURBSFiniteElement *first_nfe =
      dynamic_cast<const NURBSFiniteElement *>(nodes_fes->GetFE(0));
   if (first_nfe == nullptr || first_nfe->KnotVectors().Size() != dim)
   {
      return false;
   }

   int n_cp[3] = {1, 1, 1};
   int p_axis[3] = {0, 0, 0};
   int total_cp = 1;
   for (int d = 0; d < dim; ++d)
   {
      const KnotVector *kv = first_nfe->KnotVectors()[d];
      if (kv == nullptr) { return false; }
      p_axis[d] = kv->GetOrder();
      n_cp[d] = kv->GetNCP();
      if (n_cp[d] < 2) { return false; }
      total_cp *= n_cp[d];
   }
   if (total_cp != nodes_fes->GetNDofs()) { return false; }

   Array<int> lex_to_dof(total_cp);
   lex_to_dof = -1;
   Array<int> dofs;
   int local_total = 1;
   for (int d = 0; d < dim; ++d) { local_total *= (p_axis[d] + 1); }

   for (int elem = 0; elem < mesh.GetNE(); ++elem)
   {
      const NURBSFiniteElement *nfe =
         dynamic_cast<const NURBSFiniteElement *>(nodes_fes->GetFE(elem));
      if (nfe == nullptr || nfe->GetIJK() == nullptr) { return false; }
      const int *ijk = nfe->GetIJK();
      nodes_fes->GetElementDofs(elem, dofs);
      if (dofs.Size() != local_total) { return false; }
      for (int loc = 0; loc < local_total; ++loc)
      {
         int rem = loc;
         int lex = 0;
         int stride = 1;
         for (int d = 0; d < dim; ++d)
         {
            const int nloc = p_axis[d] + 1;
            const int c = ijk[d] + (rem % nloc);
            rem /= nloc;
            if (c < 0 || c >= n_cp[d]) { return false; }
            lex += c * stride;
            stride *= n_cp[d];
         }
         lex_to_dof[lex] = dofs[loc];
      }
   }

   nodes->HostRead();
   const int strides[3] = {1, n_cp[0], n_cp[0] * n_cp[1]};
   for (int d = 0; d < dim; ++d)
   {
      Vector ref_1d(n_cp[d]);
      real_t min_c = std::numeric_limits<real_t>::max();
      real_t max_c = std::numeric_limits<real_t>::lowest();
      for (int i = 0; i < n_cp[d]; ++i)
      {
         const int dof = lex_to_dof[i * strides[d]];
         if (dof < 0) { return false; }
         const real_t v = (*nodes)(nodes_fes->DofToVDof(dof, d));
         if (!std::isfinite(static_cast<double>(v))) { return false; }
         ref_1d(i) = v;
         min_c = std::min(min_c, v);
         max_c = std::max(max_c, v);
      }
      const real_t span = max_c - min_c;
      if (!std::isfinite(static_cast<double>(span)) || span <= real_t(0))
      {
         return false;
      }
      const real_t mono_tol = base_tol * span;
      const real_t sep_tol =
         base_tol * std::max(span, std::max(std::abs(min_c), std::abs(max_c)));
      for (int i = 1; i < n_cp[d]; ++i)
      {
         if (ref_1d(i) - ref_1d(i - 1) <= mono_tol)
         {
            return false;
         }
      }
      for (int lex = 0; lex < total_cp; ++lex)
      {
         const int dof = lex_to_dof[lex];
         if (dof < 0) { return false; }
         const int idx_d = (lex / strides[d]) % n_cp[d];
         const real_t v = (*nodes)(nodes_fes->DofToVDof(dof, d));
         if (std::abs(v - ref_1d(idx_d)) > sep_tol)
         {
            return false;
         }
      }
   }
   return true;
}

// Build a parametric-domain [0,1]^d B-spline copy of phys_mesh with identical
// topology and knot vectors, unit weights, and Greville abscissae control
// points (exact identity map x(xi) = xi) for Sangalli-Tani FD preconditioning.
std::unique_ptr<Mesh> BuildParametricProxyMesh(const Mesh &phys_mesh)
{
   std::unique_ptr<Mesh> proxy = std::make_unique<Mesh>(phys_mesh);
   const int dim = proxy->Dimension();

   NURBSExtension *mesh_nurbs = proxy->NURBSExt();
   GridFunction *nodes = proxy->GetNodes();
   MFEM_VERIFY(mesh_nurbs != nullptr && nodes != nullptr &&
               nodes->FESpace() != nullptr,
               "BuildParametricProxyMesh requires a valid NURBS mesh.");

   mesh_nurbs->GetWeights() = real_t(1.0);
   FiniteElementSpace *nodes_fes = nodes->FESpace();
   if (nodes_fes->GetNURBSext() != nullptr &&
       nodes_fes->GetNURBSext() != mesh_nurbs)
   {
      nodes_fes->GetNURBSext()->GetWeights() = real_t(1.0);
   }

   const NURBSFiniteElement *first_nfe =
      dynamic_cast<const NURBSFiniteElement *>(nodes_fes->GetFE(0));
   MFEM_VERIFY(first_nfe != nullptr && first_nfe->KnotVectors().Size() == dim,
               "Expected NURBSFiniteElement on parametric proxy mesh.");

   std::vector<Vector> greville(static_cast<std::size_t>(dim));
   int p_axis[3] = {0, 0, 0};
   int local_total = 1;
   for (int d = 0; d < dim; ++d)
   {
      const KnotVector *kv = first_nfe->KnotVectors()[d];
      MFEM_VERIFY(kv != nullptr, "Null KnotVector on parametric proxy mesh.");
      const int p_d = kv->GetOrder();
      const int n_d = kv->GetNCP();
      MFEM_VERIFY(p_d >= 1 && n_d >= 2 && kv->Size() == n_d + p_d + 1,
                  "Invalid KnotVector size along axis " << d << ".");
      p_axis[d] = p_d;
      local_total *= (p_d + 1);

      const std::size_t du = static_cast<std::size_t>(d);
      greville[du].SetSize(n_d);
      for (int i = 0; i < n_d; ++i)
      {
         real_t sum = real_t(0);
         for (int k = 1; k <= p_d; ++k)
         {
            sum += (*kv)[i + k];
         }
         greville[du](i) = sum / static_cast<real_t>(p_d);
      }
   }

   real_t *nodes_ptr = nodes->HostWrite();
   Array<int> dofs;
   for (int elem = 0; elem < proxy->GetNE(); ++elem)
   {
      const NURBSFiniteElement *nfe =
         dynamic_cast<const NURBSFiniteElement *>(nodes_fes->GetFE(elem));
      MFEM_VERIFY(nfe != nullptr && nfe->GetIJK() != nullptr,
                  "Invalid NURBSFiniteElement during proxy construction.");
      const int *ijk = nfe->GetIJK();
      nodes_fes->GetElementDofs(elem, dofs);
      MFEM_VERIFY(dofs.Size() == local_total,
                  "Unexpected element DoF count on parametric proxy mesh.");
      for (int loc = 0; loc < local_total; ++loc)
      {
         const int dof = dofs[loc];
         int rem = loc;
         for (int d = 0; d < dim; ++d)
         {
            const int nloc = p_axis[d] + 1;
            const int c = ijk[d] + (rem % nloc);
            rem /= nloc;
            nodes_ptr[nodes_fes->DofToVDof(dof, d)] =
               greville[static_cast<std::size_t>(d)](c);
         }
      }
   }

   return proxy;
}
#endif

void ValidateOptionsUpFront(const BenchmarkConfig &cfg)
{
   MFEM_VERIFY(!cfg.mesh.empty(), "--mesh must be a non-empty path.");
   MFEM_VERIFY(cfg.problem == "const-1",
               "Unsupported --problem '" << cfg.problem
               << "'. Supported value: const-1.");
   MFEM_VERIFY(cfg.ref_strategy == "k" || cfg.ref_strategy == "p" ||
               cfg.ref_strategy == "h",
               "Unsupported --ref-strategy '" << cfg.ref_strategy
               << "'. Expected k, p, or h.");
   MFEM_VERIFY(cfg.requested_order == -1 || cfg.requested_order >= 1,
               "--order must be -1 or >= 1 (got " << cfg.requested_order
               << ").");
   MFEM_VERIFY(cfg.ref_levels >= 0,
               "--ref-levels must be >= 0 (got " << cfg.ref_levels << ").");
   MFEM_VERIFY(cfg.assembly == "legacy" || cfg.assembly == "kronecker",
               "Unsupported --assembly '" << cfg.assembly
               << "'. Expected legacy or kronecker.");
   MFEM_VERIFY(cfg.solver == "cg" || cfg.solver == "gmres" ||
               cfg.solver == "minres",
               "Unsupported --solver '" << cfg.solver
               << "'. Expected cg, gmres, or minres.");
   MFEM_VERIFY(cfg.prec == "none" || cfg.prec == "jacobi" ||
               cfg.prec == "gs" || cfg.prec == "kronecker-fd",
               "Unsupported --prec '" << cfg.prec
               << "'. Expected none, jacobi, gs, or kronecker-fd.");
   MFEM_VERIFY(!(cfg.assembly == "kronecker" &&
                 (cfg.prec == "jacobi" || cfg.prec == "gs")),
               "Preconditioner '" << cfg.prec
               << "' requires an explicit SparseMatrix and is incompatible "
               << "with --assembly kronecker.");
   MFEM_VERIFY(std::isfinite(static_cast<double>(cfg.rtol)) &&
               cfg.rtol >= real_t(0.0),
               "--rtol must be finite and >= 0 (got " << cfg.rtol << ").");
   MFEM_VERIFY(std::isfinite(static_cast<double>(cfg.atol)) &&
               cfg.atol >= real_t(0.0),
               "--atol must be finite and >= 0 (got " << cfg.atol << ").");
   MFEM_VERIFY(cfg.rtol > real_t(0.0) || cfg.atol > real_t(0.0),
               "At least one of --rtol or --atol must be strictly positive.");
   MFEM_VERIFY(cfg.max_iter > 0,
               "--max-iter must be > 0 (got " << cfg.max_iter << ").");
   MFEM_VERIFY(cfg.gmres_restart > 0,
               "--gmres-restart must be > 0 (got " << cfg.gmres_restart
               << ").");
   MFEM_VERIFY(cfg.repeats >= 1,
               "--repeats must be >= 1 (got " << cfg.repeats << ").");
}

} // namespace

int main(int argc, char *argv[])
{
   BenchmarkConfig cfg;
   const char *mesh_cstr = cfg.mesh.c_str();
   const char *mesh_name_cstr = "";
   const char *problem_cstr = cfg.problem.c_str();
   const char *ref_strategy_cstr = cfg.ref_strategy.c_str();
   const char *assembly_cstr = cfg.assembly.c_str();
   const char *solver_cstr = cfg.solver.c_str();
   const char *prec_cstr = cfg.prec.c_str();
   const char *out_file_cstr = "";
   const char *run_id_cstr = "";

   OptionsParser args(argc, argv);
   args.AddOption(&mesh_cstr, "-m", "--mesh",
                  "Path to the input NURBS mesh file.");
   args.AddOption(&mesh_name_cstr, "-mn", "--mesh-name",
                  "Logical name for the mesh (optional; derived standalone).");
   args.AddOption(&problem_cstr, "-prob", "--problem",
                  "PDE problem identifier (const-1).");
   args.AddOption(&ref_strategy_cstr, "-rs", "--ref-strategy",
                  "Refinement strategy: k, p, or h.");
   args.AddOption(&cfg.requested_order, "-o", "--order",
                  "Target NURBS polynomial order (-1 keeps base mesh order).");
   args.AddOption(&cfg.ref_levels, "-r", "--ref-levels",
                  "Number of uniform h-refinement passes (>= 0).");
   args.AddOption(&assembly_cstr, "-asm", "--assembly",
                  "Operator assembly method: legacy or kronecker.");
   args.AddOption(&solver_cstr, "-sol", "--solver",
                  "Iterative Krylov solver: cg, gmres, or minres.");
   args.AddOption(&prec_cstr, "-prec", "--prec",
                  "Preconditioner: none, jacobi, gs, or kronecker-fd.");
   args.AddOption(&cfg.rtol, "-rtol", "--rtol",
                  "Relative residual convergence tolerance.");
   args.AddOption(&cfg.atol, "-atol", "--atol",
                  "Absolute residual convergence tolerance.");
   args.AddOption(&cfg.max_iter, "-mi", "--max-iter",
                  "Maximum number of Krylov iterations (> 0).");
   args.AddOption(&cfg.gmres_restart, "-kdim", "--gmres-restart",
                  "Restart subspace dimension for GMRES (> 0).");
   args.AddOption(&cfg.repeats, "-rep", "--repeats",
                  "Number of timed solve repetitions (>= 1).");
   args.AddOption(&cfg.verify, "-ver", "--verify",
                  "-no-ver", "--no-verify",
                  "Run preconditioner stale-output and symmetry checks.");
   args.AddOption(&cfg.record_residuals, "-rec", "--record-residuals",
                  "-no-rec", "--no-record-residuals",
                  "Record per-iteration residual norms in an untimed pass.");
   args.AddOption(&out_file_cstr, "-out", "--out-file",
                  "Destination path for the JSON benchmark report.");
   args.AddOption(&run_id_cstr, "-id", "--run-id",
                  "External benchmark run identifier for JSON output.");
   args.AddOption(&cfg.quiet, "-q", "--quiet",
                  "-no-q", "--no-quiet",
                  "Suppress standard console output.");

   args.Parse();
   if (!args.Good())
   {
      args.PrintUsage(mfem::out);
      return 1;
   }
   if (!cfg.quiet)
   {
      args.PrintOptions(mfem::out);
   }

   cfg.mesh = mesh_cstr;
   cfg.mesh_name = mesh_name_cstr;
   cfg.problem = problem_cstr;
   cfg.ref_strategy = ref_strategy_cstr;
   cfg.assembly = assembly_cstr;
   cfg.solver = solver_cstr;
   cfg.prec = prec_cstr;
   cfg.out_file = out_file_cstr;
   cfg.run_id = run_id_cstr;

   ValidateOptionsUpFront(cfg);

   ks::ReportEmitter report(cfg.run_id, "ok");

   // Only set mesh_name when explicitly provided or running standalone without
   // a runner-supplied run_id, so BenchmarkRunner path_aliases metadata is
   // never overwritten by a filename fallback.
   if (!cfg.mesh_name.empty())
   {
      report.Metadata("mesh_name", cfg.mesh_name);
   }
   else if (cfg.run_id.empty())
   {
      report.Metadata("mesh_name", DeriveMeshName(cfg.mesh));
   }

   double total_sec = 0.0;

   // Stage 1: Mesh Loading
   ks::ReportEmitter::ScopedTimerGuard t_mesh =
      report.ScopedTimer("mesh_load");
   Mesh mesh(cfg.mesh.c_str(), 1, 1);
   total_sec += t_mesh.Stop();

   const FiniteElementSpace *nodal_fes = mesh.GetNodalFESpace();
   const NURBSExtension *mesh_nurbs = mesh.NURBSExt();
   MFEM_VERIFY(mesh_nurbs != nullptr && nodal_fes != nullptr &&
               dynamic_cast<const NURBSFECollection *>(nodal_fes->FEColl()) !=
               nullptr,
               "Loaded mesh must possess a NURBS nodal finite element space.");
   MFEM_VERIFY(mesh.GetNE() > 0,
               "Loaded mesh must contain at least one element.");
   MFEM_VERIFY(mesh.bdr_attributes.Size() > 0 &&
               mesh.bdr_attributes.Max() > 0,
               "Loaded mesh must define at least one boundary attribute.");

   const int nkv = mesh_nurbs->GetNKV();
   MFEM_VERIFY(nkv > 0, "NURBS mesh must define at least one knot vector.");
   const int base_order = mesh_nurbs->GetKnotVector(0)->GetOrder();
   for (int kv = 1; kv < nkv; ++kv)
   {
      MFEM_VERIFY(mesh_nurbs->GetKnotVector(kv)->GetOrder() == base_order,
                  "Anisotropic NURBS base orders across knot vectors are not "
                  "supported (kv 0 has order " << base_order << ", kv " << kv
                  << " has order "
                  << mesh_nurbs->GetKnotVector(kv)->GetOrder() << ").");
   }
   if (cfg.assembly == "kronecker" || cfg.prec == "kronecker-fd")
   {
      MFEM_VERIFY(mesh_nurbs->GetNP() == 1,
                  "Kronecker assembly and kronecker-fd preconditioner require "
                  "a single-patch NURBS mesh (got " << mesh_nurbs->GetNP()
                  << " patches).");
   }

   const int dim = mesh.Dimension();
   MFEM_VERIFY(cfg.requested_order == -1 || cfg.requested_order >= base_order,
               "Target --order (" << cfg.requested_order
               << ") cannot be less than mesh base order (" << base_order
               << ").");
   if (cfg.ref_strategy == "h")
   {
      MFEM_VERIFY(cfg.requested_order == -1 ||
                  cfg.requested_order == base_order,
                  "Degree elevation is prohibited under --ref-strategy h "
                  "(requested order " << cfg.requested_order
                  << ", base order " << base_order << ").");
   }

   const int target_order = (cfg.requested_order == -1)
                            ? base_order
                            : cfg.requested_order;
   const int rel_order = target_order - base_order;

   // Stage 2: Mesh Refinement
   ks::ReportEmitter::ScopedTimerGuard t_ref =
      report.ScopedTimer("refinement");
   if (cfg.ref_strategy == "k")
   {
      if (rel_order > 0)
      {
         mesh.DegreeElevate(rel_order, target_order);
      }
      for (int l = 0; l < cfg.ref_levels; ++l)
      {
         mesh.UniformRefinement();
      }
   }
   else if (cfg.ref_strategy == "p")
   {
      for (int l = 0; l < cfg.ref_levels; ++l)
      {
         mesh.UniformRefinement();
      }
      if (rel_order > 0)
      {
         mesh.DegreeElevate(rel_order, target_order);
      }
   }
   else // "h"
   {
      for (int l = 0; l < cfg.ref_levels; ++l)
      {
         mesh.UniformRefinement();
      }
   }
   total_sec += t_ref.Stop();

   // Stage 3: Finite Element Space and Boundary Setup
   ks::ReportEmitter::ScopedTimerGuard t_fes =
      report.ScopedTimer("fespace_setup");
   const FiniteElementCollection *fec = mesh.GetNodalFESpace()->FEColl();
   FiniteElementSpace fespace(&mesh, fec);
   Array<int> ess_bdr(mesh.bdr_attributes.Max());
   ess_bdr = 1;
   Array<int> ess_tdof_list;
   fespace.GetEssentialTrueDofs(ess_bdr, ess_tdof_list);
   total_sec += t_fes.Stop();

   const NURBSExtension *fes_nurbs = fespace.GetNURBSext();
   MFEM_VERIFY(fes_nurbs != nullptr && fes_nurbs->GetNKV() > 0,
               "FiniteElementSpace is missing a valid NURBSExtension.");
   const int resolved_order = fes_nurbs->GetKnotVector(0)->GetOrder();
   const int num_elements = mesh.GetNE();
   const int num_tdofs = fespace.GetTrueVSize();
   const int num_ess_dofs = ess_tdof_list.Size();
   const int num_free_dofs = num_tdofs - num_ess_dofs;
   MFEM_VERIFY(num_free_dofs > 0,
               "Problem has 0 free DoFs (num_tdofs=" << num_tdofs
               << ", num_ess_dofs=" << num_ess_dofs
               << "). Increase --ref-levels or --order.");

   // Record input parameters (resolved_order reflects actual elevated degree).
   report.Param("mesh", cfg.mesh);
   report.Param("problem", cfg.problem);
   report.Param("ref_strategy", cfg.ref_strategy);
   report.Param("requested_order", cfg.requested_order);
   report.Param("order", resolved_order);
   report.Param("ref_levels", cfg.ref_levels);
   report.Param("assembly", cfg.assembly);
   report.Param("solver", cfg.solver);
   report.Param("prec", cfg.prec);
   report.Param("rtol", static_cast<double>(cfg.rtol));
   report.Param("atol", static_cast<double>(cfg.atol));
   report.Param("max_iter", cfg.max_iter);
   report.Param("gmres_restart", cfg.gmres_restart);
   report.Param("repeats", cfg.repeats);
   report.Param("verify", cfg.verify);
   report.Param("record_residuals", cfg.record_residuals);

   report.Metric("dim", dim);
   report.Metric("base_order", base_order);
   report.Metric("num_elements", num_elements);
   report.Metric("num_tdofs", num_tdofs);
   report.Metric("num_free_dofs", num_free_dofs);
   report.Metric("num_ess_dofs", num_ess_dofs);

   // Stage 4: Right-Hand-Side Assembly
   ConstantCoefficient one(real_t(1.0));
   LinearForm b(&fespace);
   ks::ReportEmitter::ScopedTimerGuard t_rhs =
      report.ScopedTimer("rhs_assembly");
   b.AddDomainIntegrator(new DomainLFIntegrator(one));
   b.Assemble();
   total_sec += t_rhs.Stop();

   // Stage 5: Operator Assembly and Linear System Formation
   GridFunction x(&fespace);
   x = real_t(0.0);

   BilinearForm a(&fespace);
   OperatorPtr A;
   Vector B, X;

   ks::ReportEmitter::ScopedTimerGuard t_op =
      report.ScopedTimer("operator_assembly");
   if (cfg.assembly == "kronecker")
   {
      a.SetAssemblyLevel(AssemblyLevel::KRONECKER);
   }
   a.AddDomainIntegrator(new DiffusionIntegrator(one));
   a.Assemble();
   a.FormLinearSystem(ess_tdof_list, x, b, A, X, B);
   total_sec += t_op.Stop();

   Operator *A_op = A.Ptr();
   SparseMatrix *A_sp = A.Is<SparseMatrix>();
   MFEM_VERIFY(A_op != nullptr, "Failed to assemble system operator.");
   const std::int64_t matrix_nnz =
      (A_sp != nullptr)
      ? static_cast<std::int64_t>(A_sp->NumNonZeroElems())
      : 0;
   report.Metric("matrix_nnz", matrix_nnz);

   // Stage 6: Preconditioner Setup (only executed leaf stages are emitted)
#ifdef MFEM_USE_LAPACK
   // Keep all Kronecker-FD factor/index storage in outer scope so it strictly
   // outlives fd_solver and prec.
   Array<int> full_sizes_1d;
   std::vector<Array<int>> free_dofs_1d;
   Array<int> tensor_to_tdof;
   std::vector<DenseMatrix> eigvecs;
   std::vector<Vector> eigvals;
   Array<int> id_lex2glob;
   std::unique_ptr<FastDiagonalizationSolver> fd_solver;
#endif
   std::unique_ptr<Solver> prec;
   double prec_setup_total = 0.0;

   if (cfg.prec == "jacobi")
   {
      MFEM_VERIFY(A_sp != nullptr,
                  "Preconditioner 'jacobi' requires an explicit SparseMatrix "
                  "system operator.");
      ks::ReportEmitter::ScopedTimerGuard t_prec =
         report.ScopedTimer("prec_setup");
      prec = std::make_unique<DSmoother>(*A_sp);
      prec_setup_total = t_prec.Stop();
      report.Metric("prec_setup_total_sec", prec_setup_total);
      total_sec += prec_setup_total;
   }
   else if (cfg.prec == "gs")
   {
      MFEM_VERIFY(A_sp != nullptr,
                  "Preconditioner 'gs' requires an explicit SparseMatrix "
                  "system operator.");
      ks::ReportEmitter::ScopedTimerGuard t_prec =
         report.ScopedTimer("prec_setup");
      // Explicit type = 0 (symmetric Gauss-Seidel) for CG / MINRES symmetry.
      prec = std::make_unique<GSSmoother>(*A_sp, 0);
      prec_setup_total = t_prec.Stop();
      report.Metric("prec_setup_total_sec", prec_setup_total);
      total_sec += prec_setup_total;
   }
   else if (cfg.prec == "kronecker-fd")
   {
#ifndef MFEM_USE_LAPACK
      MFEM_ABORT("Preconditioner 'kronecker-fd' requires MFEM_USE_LAPACK.");
#else
      MFEM_VERIFY(dim == 2,
                  "Preconditioner 'kronecker-fd' requires a 2D mesh (got dim = "
                  << dim << ").");

      std::unique_ptr<Mesh> param_mesh;
      std::unique_ptr<FiniteElementSpace> param_fespace;
      std::unique_ptr<BilinearForm> a_kron_prec;
      std::vector<DenseMatrix> K_free;
      std::vector<DenseMatrix> M_free;
      bool uses_param_proxy = false;

      ks::ReportEmitter::ScopedTimerGuard t_uni =
         report.ScopedTimer("prec_univariate_assembly");
      const KroneckerBilinearFormExtension *kext = nullptr;
      if (cfg.assembly == "kronecker")
      {
         kext = dynamic_cast<const KroneckerBilinearFormExtension *>(
                   a.GetExtension());
      }
      else if (IsSeparableConstantWeightNURBS(mesh))
      {
         a_kron_prec = std::make_unique<BilinearForm>(&fespace);
         a_kron_prec->SetAssemblyLevel(AssemblyLevel::KRONECKER);
         a_kron_prec->AddDomainIntegrator(new DiffusionIntegrator(one));
         a_kron_prec->Assemble();
         kext = dynamic_cast<const KroneckerBilinearFormExtension *>(
                   a_kron_prec->GetExtension());
      }
      else
      {
         uses_param_proxy = true;
         param_mesh = BuildParametricProxyMesh(mesh);
         const FiniteElementCollection *param_fec =
            param_mesh->GetNodalFESpace()->FEColl();
         param_fespace =
            std::make_unique<FiniteElementSpace>(param_mesh.get(), param_fec);
         MFEM_VERIFY(param_fespace->GetTrueVSize() == fespace.GetTrueVSize(),
                     "Parametric proxy TrueVSize mismatch.");
         Array<int> param_ess_tdof_list;
         param_fespace->GetEssentialTrueDofs(ess_bdr, param_ess_tdof_list);
         MFEM_VERIFY(param_ess_tdof_list == ess_tdof_list,
                     "Parametric proxy essential DoF list does not match "
                     "physical space.");

         a_kron_prec = std::make_unique<BilinearForm>(param_fespace.get());
         a_kron_prec->SetAssemblyLevel(AssemblyLevel::KRONECKER);
         a_kron_prec->AddDomainIntegrator(new DiffusionIntegrator(one));
         a_kron_prec->Assemble();
         kext = dynamic_cast<const KroneckerBilinearFormExtension *>(
                   a_kron_prec->GetExtension());
      }
      MFEM_VERIFY(kext != nullptr && kext->IsAssembled(),
                  "Failed to obtain assembled KroneckerBilinearFormExtension.");
      ExtractFreeUnivariateFactors(*kext, fespace, ess_tdof_list,
                                   K_free, M_free,
                                   full_sizes_1d, free_dofs_1d,
                                   tensor_to_tdof);
      const double dt_uni = t_uni.Stop();

      report.Metric("prec_uses_param_proxy", uses_param_proxy);
      for (int d = 0; d < dim; ++d)
      {
         const std::size_t du = static_cast<std::size_t>(d);
         report.Metric("full_size_1d_" + std::to_string(d), full_sizes_1d[d]);
         report.Metric("free_size_1d_" + std::to_string(d),
                       K_free[du].Height());
      }

      eigvecs.resize(static_cast<std::size_t>(dim));
      eigvals.resize(static_cast<std::size_t>(dim));
      ks::ReportEmitter::ScopedTimerGuard t_eig =
         report.ScopedTimer("prec_eigendecomp");
      for (int d = 0; d < dim; ++d)
      {
         const std::size_t du = static_cast<std::size_t>(d);
         const int n_d = K_free[du].Height();
         eigvals[du].SetSize(n_d);
         eigvecs[du].SetSize(n_d, n_d);
         const BandMatrix K_band(K_free[du]);
         const BandMatrix M_band(M_free[du]);
         K_band.Eigensystem(M_band, eigvals[du], eigvecs[du]);
      }
      const double dt_eig = t_eig.Stop();

      for (int d = 0; d < dim; ++d)
      {
         const std::size_t du = static_cast<std::size_t>(d);
         const int n_d = K_free[du].Height();
         MFEM_VERIFY(eigvals[du].Size() == n_d &&
                     eigvecs[du].Height() == n_d &&
                     eigvecs[du].Width() == n_d,
                     "Invalid eigensystem dimensions along axis " << d << ".");
         eigvals[du].HostRead();
         for (int i = 0; i < n_d; ++i)
         {
            const real_t ev = eigvals[du](i);
            MFEM_VERIFY(std::isfinite(static_cast<double>(ev)) &&
                        ev > real_t(0.0),
                        "Non-positive or non-finite 1D eigenvalue ("
                        << ev << ") along axis " << d << ".");
         }
      }

      ks::ReportEmitter::ScopedTimerGuard t_fd =
         report.ScopedTimer("prec_fd_construct");
      const int nx = eigvecs[0].Height();
      const int ny = eigvecs[1].Height();
      const int n_free = nx * ny;
      id_lex2glob.SetSize(n_free);
      for (int i = 0; i < n_free; ++i)
      {
         id_lex2glob[i] = i;
      }
      // 2D Laplacian is M_y (x) K_x + K_y (x) M_x => alpha = 1.0, beta = 1.0.
      fd_solver = std::make_unique<FastDiagonalizationSolver>(
                     eigvecs[0], eigvals[0], eigvecs[1], eigvals[1],
                     real_t(1.0), real_t(1.0), id_lex2glob, n_free);
      prec = std::make_unique<KroneckerPreconditioner>(
                num_tdofs, ess_tdof_list, full_sizes_1d,
                free_dofs_1d, tensor_to_tdof, *fd_solver);
      const double dt_fd = t_fd.Stop();

      prec_setup_total = dt_uni + dt_eig + dt_fd;
      report.Metric("prec_setup_total_sec", prec_setup_total);
      total_sec += prec_setup_total;
#endif
   }

   // Stage 7: Krylov Solve and Timing Repetitions (strictly monitor-free)
   ResidualRecorder recorder;
   std::unique_ptr<IterativeSolver> solver;
   if (cfg.solver == "cg")
   {
      solver = std::make_unique<CGSolver>();
   }
   else if (cfg.solver == "gmres")
   {
      std::unique_ptr<GMRESSolver> gmres = std::make_unique<GMRESSolver>();
      gmres->SetKDim(cfg.gmres_restart);
      solver = std::move(gmres);
   }
   else // "minres"
   {
      solver = std::make_unique<MINRESSolver>();
   }

   solver->SetRelTol(cfg.rtol);
   solver->SetAbsTol(cfg.atol);
   solver->SetMaxIter(cfg.max_iter);
   solver->SetPrintLevel(cfg.quiet ? -1 : 1);
   solver->SetOperator(*A_op);
   if (prec != nullptr)
   {
      solver->SetPreconditioner(*prec);
   }

   Vector X_init(X);
   std::vector<double> solve_repeats;
   solve_repeats.reserve(static_cast<std::size_t>(cfg.repeats));
   for (int rep = 0; rep < cfg.repeats; ++rep)
   {
      X = X_init;
      const Clock::time_point t_solve_start = Clock::now();
      solver->Mult(B, X);
      const Clock::time_point t_solve_end = Clock::now();
      solve_repeats.push_back(ElapsedSeconds(t_solve_start, t_solve_end));
   }

   const bool converged = (solver->GetConverged() != 0);
   const int iterations = solver->GetNumIterations();
   const double initial_norm = static_cast<double>(solver->GetInitialNorm());
   const double final_norm = static_cast<double>(solver->GetFinalNorm());

   a.RecoverFEMSolution(X, b, x);

   const double solve_median = ComputeMedian(solve_repeats);
   total_sec += solve_median;

   report.Timing("solve", solve_median);
   report.Series("solve_repeats", solve_repeats);

   report.Metric("converged", converged);
   report.Metric("iterations", iterations);
   report.Metric("initial_norm", initial_norm);
   report.Metric("final_norm", final_norm);
   if (initial_norm > 0.0 && std::isfinite(final_norm))
   {
      report.Metric("final_rel_residual", final_norm / initial_norm);
   }
   if (iterations > 0)
   {
      report.Metric("solve_per_iter_sec",
                    solve_median / static_cast<double>(iterations));
      if (initial_norm > 0.0 && final_norm > 0.0)
      {
         report.Metric("avg_reduction_factor",
                       std::pow(final_norm / initial_norm,
                                1.0 / static_cast<double>(iterations)));
      }
   }
   report.Metric("total_sec", total_sec);

   // Stage 8: System Memory Capture (prior to untimed residual / verification)
   report.Metric("peak_rss_kb", GetPeakRssKB());

   // Separate untimed residual-recording pass so monitor overhead never skews
   // benchmark solve timings.
   if (cfg.record_residuals)
   {
      Vector X_mon(X_init);
      recorder.Reset();
      solver->SetPrintLevel(-1);
      solver->SetMonitor(recorder);
      solver->Mult(B, X_mon);

      if (!recorder.history.empty())
      {
         bool all_finite = true;
         for (std::size_t i = 0; i < recorder.history.size(); ++i)
         {
            if (!std::isfinite(recorder.history[i]))
            {
               all_finite = false;
               break;
            }
         }
         if (all_finite)
         {
            report.Series("residual", recorder.history);
            if (initial_norm > 0.0)
            {
               std::vector<double> rel_hist(recorder.history.size());
               for (std::size_t i = 0; i < recorder.history.size(); ++i)
               {
                  rel_hist[i] = recorder.history[i] / initial_norm;
               }
               report.Series("rel_residual", rel_hist);
            }
         }
      }
   }

   // Optional Preconditioner Verification (excluded from all pipeline timings)
   if (cfg.verify && prec != nullptr)
   {
      const int n_in = prec->Width();
      const int n_out = prec->Height();
      MFEM_VERIFY(n_in == n_out && n_in > 0,
                  "Preconditioner must be square and non-empty (got "
                  << n_out << "x" << n_in << ").");

      Vector u(n_in);
      u.Randomize(3);
      Vector v(n_in);
      v.Randomize(4);

      Vector pu(n_out);
      pu = real_t(0.0);
      prec->Mult(u, pu);
      const double pu_norm = static_cast<double>(pu.Norml2());
      MFEM_VERIFY(std::isfinite(pu_norm) && pu_norm > 0.0,
                  "Verification failed: preconditioner returned zero or "
                  "non-finite output on non-zero random input.");

      Vector pu_dirty(n_out);
      pu_dirty = real_t(1e6);
      prec->Mult(u, pu_dirty);

      Vector diff(pu_dirty);
      diff -= pu;
      const double prec_stale_y_err =
         static_cast<double>(diff.Norml2()) / pu_norm;

      Vector pv(n_out);
      pv = real_t(0.0);
      prec->Mult(v, pv);

      const double u_norm = static_cast<double>(u.Norml2());
      const double v_norm = static_cast<double>(v.Norml2());
      const double pv_norm = static_cast<double>(pv.Norml2());
      const double sym_scale = std::max(pu_norm * v_norm, u_norm * pv_norm);
      MFEM_VERIFY(std::isfinite(sym_scale) && sym_scale > 0.0,
                  "Verification failed: degenerate symmetry norm scale.");

      const double pu_dot_v = static_cast<double>(InnerProduct(pu, v));
      const double u_dot_pv = static_cast<double>(InnerProduct(u, pv));
      const double prec_sym_err = std::abs(pu_dot_v - u_dot_pv) / sym_scale;

      report.Metric("prec_sym_err", prec_sym_err);
      report.Metric("prec_stale_y_err", prec_stale_y_err);

      if (!cfg.quiet)
      {
         mfem::out << "Verification: prec_stale_y_err=" << prec_stale_y_err
                   << " prec_sym_err=" << prec_sym_err << '\n';
      }
   }

   if (!cfg.quiet)
   {
      mfem::out << "solver=" << cfg.solver
                << " prec=" << cfg.prec
                << " converged=" << (converged ? 1 : 0)
                << " iterations=" << iterations
                << " final_norm=" << final_norm
                << " solve_sec=" << solve_median << '\n';
   }

   if (!cfg.out_file.empty())
   {
      report.WriteFile(cfg.out_file);
   }

   return 0;
}
