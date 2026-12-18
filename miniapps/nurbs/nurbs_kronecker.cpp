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

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <locale>
#include <memory>
#include <sstream>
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

struct ProblemStats
{
   int dim = 0;
   int base_order = 0;
   int order = 0;
   int num_elements = 0;
   int num_tdofs = 0;
   int num_free_dofs = 0;
   int num_ess_dofs = 0;
   std::vector<int> full_sizes_1d;
   std::vector<int> free_sizes_1d;
   std::int64_t matrix_nnz = 0;
};

struct StageTimings
{
   double mesh_load = 0.0;
   double refinement = 0.0;
   double fespace_setup = 0.0;
   double operator_assembly = 0.0;
   double rhs_assembly = 0.0;
   double prec_setup_total = 0.0;
   double prec_univariate_assembly = 0.0;
   double prec_eigendecomp = 0.0;
   double prec_fd_construct = 0.0;
   double solve = 0.0;
   std::vector<double> solve_repeats;
   double solve_per_iter = 0.0;
   double total = 0.0;
};

struct ConvergenceStats
{
   bool converged = false;
   int iterations = 0;
   double initial_norm = 0.0;
   double final_norm = 0.0;
   double avg_reduction_factor = 0.0;
   std::vector<double> residual_history;
};

struct VerificationStats
{
   bool enabled = false;
   bool executed = false;
   double prec_sym_err = 0.0;
   double prec_stale_y_err = 0.0;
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
   return std::chrono::duration<double>(end - start).count();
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
   const size_t n = sorted.size();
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
   int *fs_dst = full_sizes_1d.HostWrite();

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
      fs_dst[d] = nd;
      MFEM_VERIFY(prod_full <= full_size / nd,
                  "Product of 1D Kronecker sizes exceeds TrueVSize.");
      prod_full *= nd;
   }
   MFEM_VERIFY(prod_full == full_size,
               "Product of 1D Kronecker sizes (" << prod_full
               << ") does not match TrueVSize (" << full_size << ").");

   std::vector<char> is_ess_tdof(static_cast<size_t>(full_size), 0);
   const int *ess_ptr = ess_tdof_list.HostRead();
   for (int i = 0; i < ess_tdof_list.Size(); ++i)
   {
      const int tdof = ess_ptr[i];
      MFEM_VERIFY(tdof >= 0 && tdof < full_size,
                  "Essential true DoF index out of range.");
      is_ess_tdof[static_cast<size_t>(tdof)] = 1;
   }

   const int *fs_read = full_sizes_1d.HostRead();
   std::vector<std::vector<char>> is_free_1d(static_cast<size_t>(dim));
   for (int d = 0; d < dim; ++d)
   {
      is_free_1d[static_cast<size_t>(d)].assign(
         static_cast<size_t>(fs_read[d]), 0);
   }

   std::vector<char> seen_tdof(static_cast<size_t>(full_size), 0);
   const int *t2g = tensor_to_tdof.HostRead();
   int free_count = 0;
   for (int t = 0; t < full_size; ++t)
   {
      const int tdof = t2g[t];
      MFEM_VERIFY(tdof >= 0 && tdof < full_size &&
                  !seen_tdof[static_cast<size_t>(tdof)],
                  "Invalid or non-bijective lex_to_mfem permutation.");
      seen_tdof[static_cast<size_t>(tdof)] = 1;

      if (!is_ess_tdof[static_cast<size_t>(tdof)])
      {
         ++free_count;
         int rem = t;
         for (int d = 0; d < dim; ++d)
         {
            const int nd = fs_read[d];
            const int idx_d = rem % nd;
            rem /= nd;
            is_free_1d[static_cast<size_t>(d)]
            [static_cast<size_t>(idx_d)] = 1;
         }
      }
   }

   free_dofs_1d.resize(static_cast<size_t>(dim));
   int prod_free = 1;
   for (int d = 0; d < dim; ++d)
   {
      const size_t du = static_cast<size_t>(d);
      const int nd = fs_read[d];
      free_dofs_1d[du].DeleteAll();
      for (int i = 0; i < nd; ++i)
      {
         if (is_free_1d[du][static_cast<size_t>(i)])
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

   K_free.resize(static_cast<size_t>(dim));
   M_free.resize(static_cast<size_t>(dim));
   for (int d = 0; d < dim; ++d)
   {
      const size_t du = static_cast<size_t>(d);
      const DenseMatrix &Kd = kext.GetStiffness1D(d);
      const DenseMatrix &Md = kext.GetMass1D(d);
      const int n_full = Kd.Height();
      const int n_free = free_dofs_1d[du].Size();

      K_free[du].SetSize(n_free, n_free);
      M_free[du].SetSize(n_free, n_free);

      const real_t *K_src = Kd.HostRead();
      const real_t *M_src = Md.HostRead();
      real_t *K_dst = K_free[du].HostWrite();
      real_t *M_dst = M_free[du].HostWrite();
      const int *fidx = free_dofs_1d[du].HostRead();

      for (int j = 0; j < n_free; ++j)
      {
         const int cj = fidx[j];
         for (int i = 0; i < n_free; ++i)
         {
            const int ri = fidx[i];
            K_dst[i + j * n_free] = K_src[ri + cj * n_full];
            M_dst[i + j * n_free] = M_src[ri + cj * n_full];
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

   // Check constant strictly positive weights on both mesh and nodal extensions.
   const NURBSExtension *weight_exts[2] =
   {
      nurbs_ext, nodes->FESpace()->GetNURBSext()
   };
   for (int e = 0; e < 2; ++e)
   {
      const Vector &w = weight_exts[e]->GetWeights();
      if (w.Size() <= 0) { return false; }
      const real_t *wp = w.HostRead();
      const real_t w0 = wp[0];
      if (!std::isfinite(static_cast<double>(w0)) || w0 <= real_t(0))
      {
         return false;
      }
      const real_t wtol = base_tol * w0;
      for (int i = 1; i < w.Size(); ++i)
      {
         if (std::abs(wp[i] - w0) > wtol) { return false; }
      }
   }

   const FiniteElementSpace *nodes_fes = nodes->FESpace();
   const auto *first_nfe =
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

   std::vector<int> lex_to_dof(static_cast<size_t>(total_cp), -1);
   Array<int> dofs;
   int local_total = 1;
   for (int d = 0; d < dim; ++d) { local_total *= (p_axis[d] + 1); }

   for (int elem = 0; elem < mesh.GetNE(); ++elem)
   {
      const auto *nfe =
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
         lex_to_dof[static_cast<size_t>(lex)] = dofs[loc];
      }
   }

   const real_t *coords = nodes->HostRead();
   int strides[3] = {1, n_cp[0], n_cp[0] * n_cp[1]};
   for (int d = 0; d < dim; ++d)
   {
      std::vector<real_t> ref_1d(static_cast<size_t>(n_cp[d]));
      real_t min_c = std::numeric_limits<real_t>::max();
      real_t max_c = std::numeric_limits<real_t>::lowest();
      for (int i = 0; i < n_cp[d]; ++i)
      {
         const int dof = lex_to_dof[static_cast<size_t>(i * strides[d])];
         if (dof < 0) { return false; }
         const real_t v = coords[nodes_fes->DofToVDof(dof, d)];
         if (!std::isfinite(static_cast<double>(v))) { return false; }
         ref_1d[static_cast<size_t>(i)] = v;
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
         if (ref_1d[static_cast<size_t>(i)] -
             ref_1d[static_cast<size_t>(i - 1)] <= mono_tol)
         {
            return false;
         }
      }
      for (int lex = 0; lex < total_cp; ++lex)
      {
         const int dof = lex_to_dof[static_cast<size_t>(lex)];
         if (dof < 0) { return false; }
         const int idx_d = (lex / strides[d]) % n_cp[d];
         const real_t v = coords[nodes_fes->DofToVDof(dof, d)];
         if (std::abs(v - ref_1d[static_cast<size_t>(idx_d)]) > sep_tol)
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
   auto proxy = std::make_unique<Mesh>(phys_mesh);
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

   const auto *first_nfe =
      dynamic_cast<const NURBSFiniteElement *>(nodes_fes->GetFE(0));
   MFEM_VERIFY(first_nfe != nullptr && first_nfe->KnotVectors().Size() == dim,
               "Expected NURBSFiniteElement on parametric proxy mesh.");

   std::vector<std::vector<real_t>> greville(static_cast<size_t>(dim));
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

      greville[static_cast<size_t>(d)].resize(static_cast<size_t>(n_d));
      for (int i = 0; i < n_d; ++i)
      {
         real_t sum = real_t(0);
         for (int k = 1; k <= p_d; ++k)
         {
            sum += (*kv)[i + k];
         }
         greville[static_cast<size_t>(d)][static_cast<size_t>(i)] =
            sum / static_cast<real_t>(p_d);
      }
   }

   real_t *nodes_ptr = nodes->HostWrite();
   Array<int> dofs;
   for (int elem = 0; elem < proxy->GetNE(); ++elem)
   {
      const auto *nfe =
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
               greville[static_cast<size_t>(d)][static_cast<size_t>(c)];
         }
      }
   }

   return proxy;
}
#endif

std::string JsonEscapeString(const std::string &s)
{
   static const char hex[] = "0123456789abcdef";
   std::string out;
   out.reserve(s.size() + 2);
   out.push_back('"');
   for (unsigned char c : s)
   {
      switch (c)
      {
         case '"':  out += "\\\""; break;
         case '\\': out += "\\\\"; break;
         case '\b': out += "\\b";  break;
         case '\f': out += "\\f";  break;
         case '\n': out += "\\n";  break;
         case '\r': out += "\\r";  break;
         case '\t': out += "\\t";  break;
         default:
            if (c < 0x20)
            {
               out += "\\u00";
               out.push_back(hex[(c >> 4) & 0x0f]);
               out.push_back(hex[c & 0x0f]);
            }
            else
            {
               out.push_back(static_cast<char>(c));
            }
            break;
      }
   }
   out.push_back('"');
   return out;
}

const char *JsonFormatBool(bool v)
{
   return v ? "true" : "false";
}

std::string JsonFormatReal(double value)
{
   if (!std::isfinite(value))
   {
      return "null";
   }
   if (value == 0.0)
   {
      value = 0.0; // Normalize -0.0 to 0.0.
   }
   std::ostringstream oss;
   oss.imbue(std::locale::classic());
   oss << std::setprecision(17) << value;
   return oss.str();
}

std::string JsonFormatNullableReal(bool has_value, double value)
{
   return has_value ? JsonFormatReal(value) : "null";
}

std::string JsonFormatIntArray(const std::vector<int> &vals)
{
   std::ostringstream oss;
   oss.imbue(std::locale::classic());
   oss << '[';
   for (size_t i = 0; i < vals.size(); ++i)
   {
      if (i > 0)
      {
         oss << ", ";
      }
      oss << vals[i];
   }
   oss << ']';
   return oss.str();
}

std::string JsonFormatRealArray(const std::vector<double> &vals)
{
   std::ostringstream oss;
   oss.imbue(std::locale::classic());
   oss << '[';
   for (size_t i = 0; i < vals.size(); ++i)
   {
      if (i > 0)
      {
         oss << ", ";
      }
      oss << JsonFormatReal(vals[i]);
   }
   oss << ']';
   return oss.str();
}

void WriteJsonReport(std::ostream &os,
                     const BenchmarkConfig &cfg,
                     const ProblemStats &stats,
                     const StageTimings &timings,
                     const ConvergenceStats &conv,
                     const VerificationStats &verif,
                     std::int64_t peak_rss_kb)
{
   os.imbue(std::locale::classic());
   os << "{\n";
   os << "  \"schema_version\": \"2.0\",\n";
   os << "  \"run_id\": " << JsonEscapeString(cfg.run_id) << ",\n";
   os << "  \"status\": \"ok\",\n";

   os << "  \"config\": {\n";
   os << "    \"mesh_name\": " << JsonEscapeString(cfg.mesh_name) << ",\n";
   os << "    \"mesh\": " << JsonEscapeString(cfg.mesh) << ",\n";
   os << "    \"problem\": " << JsonEscapeString(cfg.problem) << ",\n";
   os << "    \"ref_strategy\": " << JsonEscapeString(cfg.ref_strategy)
      << ",\n";
   os << "    \"requested_order\": " << cfg.requested_order << ",\n";
   os << "    \"order\": " << stats.order << ",\n";
   os << "    \"ref_levels\": " << cfg.ref_levels << ",\n";
   os << "    \"assembly\": " << JsonEscapeString(cfg.assembly) << ",\n";
   os << "    \"solver\": " << JsonEscapeString(cfg.solver) << ",\n";
   os << "    \"prec\": " << JsonEscapeString(cfg.prec) << ",\n";
   os << "    \"rtol\": " << JsonFormatReal(static_cast<double>(cfg.rtol))
      << ",\n";
   os << "    \"atol\": " << JsonFormatReal(static_cast<double>(cfg.atol))
      << ",\n";
   os << "    \"max_iter\": " << cfg.max_iter << ",\n";
   os << "    \"gmres_restart\": " << cfg.gmres_restart << ",\n";
   os << "    \"repeats\": " << cfg.repeats << ",\n";
   os << "    \"verify\": " << JsonFormatBool(cfg.verify) << ",\n";
   os << "    \"record_residuals\": "
      << JsonFormatBool(cfg.record_residuals) << "\n";
   os << "  },\n";

   os << "  \"metadata\": {},\n";

   os << "  \"problem_stats\": {\n";
   os << "    \"dim\": " << stats.dim << ",\n";
   os << "    \"base_order\": " << stats.base_order << ",\n";
   os << "    \"order\": " << stats.order << ",\n";
   os << "    \"num_elements\": " << stats.num_elements << ",\n";
   os << "    \"num_tdofs\": " << stats.num_tdofs << ",\n";
   os << "    \"num_free_dofs\": " << stats.num_free_dofs << ",\n";
   os << "    \"num_ess_dofs\": " << stats.num_ess_dofs << ",\n";
   os << "    \"full_sizes_1d\": " << JsonFormatIntArray(stats.full_sizes_1d)
      << ",\n";
   os << "    \"free_sizes_1d\": " << JsonFormatIntArray(stats.free_sizes_1d)
      << ",\n";
   os << "    \"matrix_nnz\": " << stats.matrix_nnz << "\n";
   os << "  },\n";

   os << "  \"timings_sec\": {\n";
   os << "    \"mesh_load\": " << JsonFormatReal(timings.mesh_load) << ",\n";
   os << "    \"refinement\": " << JsonFormatReal(timings.refinement) << ",\n";
   os << "    \"fespace_setup\": " << JsonFormatReal(timings.fespace_setup)
      << ",\n";
   os << "    \"operator_assembly\": "
      << JsonFormatReal(timings.operator_assembly) << ",\n";
   os << "    \"rhs_assembly\": " << JsonFormatReal(timings.rhs_assembly)
      << ",\n";
   os << "    \"prec_setup_total\": "
      << JsonFormatReal(timings.prec_setup_total) << ",\n";
   os << "    \"prec_univariate_assembly\": "
      << JsonFormatReal(timings.prec_univariate_assembly) << ",\n";
   os << "    \"prec_eigendecomp\": "
      << JsonFormatReal(timings.prec_eigendecomp) << ",\n";
   os << "    \"prec_fd_construct\": "
      << JsonFormatReal(timings.prec_fd_construct) << ",\n";
   os << "    \"solve\": " << JsonFormatReal(timings.solve) << ",\n";
   os << "    \"solve_repeats\": "
      << JsonFormatRealArray(timings.solve_repeats) << ",\n";
   os << "    \"solve_per_iter\": " << JsonFormatReal(timings.solve_per_iter)
      << ",\n";
   os << "    \"total_sec\": " << JsonFormatReal(timings.total) << "\n";
   os << "  },\n";

   os << "  \"convergence\": {\n";
   os << "    \"converged\": " << JsonFormatBool(conv.converged) << ",\n";
   os << "    \"iterations\": " << conv.iterations << ",\n";
   os << "    \"initial_norm\": " << JsonFormatReal(conv.initial_norm)
      << ",\n";
   os << "    \"final_norm\": " << JsonFormatReal(conv.final_norm) << ",\n";
   os << "    \"avg_reduction_factor\": "
      << JsonFormatReal(conv.avg_reduction_factor) << ",\n";
   os << "    \"residual_history\": "
      << JsonFormatRealArray(conv.residual_history) << "\n";
   os << "  },\n";

   os << "  \"verification\": {\n";
   os << "    \"enabled\": " << JsonFormatBool(verif.enabled) << ",\n";
   os << "    \"prec_sym_err\": "
      << JsonFormatNullableReal(verif.executed, verif.prec_sym_err) << ",\n";
   os << "    \"prec_stale_y_err\": "
      << JsonFormatNullableReal(verif.executed, verif.prec_stale_y_err)
      << "\n";
   os << "  },\n";

   os << "  \"system\": {\n";
   os << "    \"peak_rss_kb\": " << peak_rss_kb << "\n";
   os << "  }\n";
   os << "}\n";
}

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
                  "Logical name for the mesh (derived from --mesh if empty).");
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
   if (cfg.mesh_name.empty())
   {
      cfg.mesh_name = DeriveMeshName(cfg.mesh);
   }
   cfg.problem = problem_cstr;
   cfg.ref_strategy = ref_strategy_cstr;
   cfg.assembly = assembly_cstr;
   cfg.solver = solver_cstr;
   cfg.prec = prec_cstr;
   cfg.out_file = out_file_cstr;
   cfg.run_id = run_id_cstr;

   ValidateOptionsUpFront(cfg);

   ProblemStats stats;
   StageTimings timings;
   ConvergenceStats conv;
   VerificationStats verif;
   verif.enabled = cfg.verify;

   // Stage 1: Mesh Loading
   const auto t_mesh_start = Clock::now();
   Mesh mesh(cfg.mesh.c_str(), 1, 1);
   const auto t_mesh_end = Clock::now();
   timings.mesh_load = ElapsedSeconds(t_mesh_start, t_mesh_end);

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
   const auto t_ref_start = Clock::now();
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
   const auto t_ref_end = Clock::now();
   timings.refinement = ElapsedSeconds(t_ref_start, t_ref_end);

   // Stage 3: Finite Element Space and Boundary Setup
   const auto t_fes_start = Clock::now();
   const FiniteElementCollection *fec = mesh.GetNodalFESpace()->FEColl();
   FiniteElementSpace fespace(&mesh, fec);
   Array<int> ess_bdr(mesh.bdr_attributes.Max());
   ess_bdr = 1;
   Array<int> ess_tdof_list;
   fespace.GetEssentialTrueDofs(ess_bdr, ess_tdof_list);
   const auto t_fes_end = Clock::now();
   timings.fespace_setup = ElapsedSeconds(t_fes_start, t_fes_end);

   stats.dim = dim;
   stats.base_order = base_order;
   const NURBSExtension *fes_nurbs = fespace.GetNURBSext();
   MFEM_VERIFY(fes_nurbs != nullptr && fes_nurbs->GetNKV() > 0,
               "FiniteElementSpace is missing a valid NURBSExtension.");
   stats.order = fes_nurbs->GetKnotVector(0)->GetOrder();
   stats.num_elements = mesh.GetNE();
   stats.num_tdofs = fespace.GetTrueVSize();
   stats.num_ess_dofs = ess_tdof_list.Size();
   stats.num_free_dofs = stats.num_tdofs - stats.num_ess_dofs;
   MFEM_VERIFY(stats.num_free_dofs > 0,
               "Problem has 0 free DoFs (num_tdofs=" << stats.num_tdofs
               << ", num_ess_dofs=" << stats.num_ess_dofs
               << "). Increase --ref-levels or --order.");

   // Stage 4: Right-Hand-Side Assembly
   ConstantCoefficient one(real_t(1.0));
   LinearForm b(&fespace);
   const auto t_rhs_start = Clock::now();
   b.AddDomainIntegrator(new DomainLFIntegrator(one));
   b.Assemble();
   const auto t_rhs_end = Clock::now();
   timings.rhs_assembly = ElapsedSeconds(t_rhs_start, t_rhs_end);

   // Stage 5: Operator Assembly and Linear System Formation
   GridFunction x(&fespace);
   x = real_t(0.0);

   BilinearForm a(&fespace);
   OperatorPtr A;
   Vector B, X;

   const auto t_op_start = Clock::now();
   if (cfg.assembly == "kronecker")
   {
      a.SetAssemblyLevel(AssemblyLevel::KRONECKER);
   }
   a.AddDomainIntegrator(new DiffusionIntegrator(one));
   a.Assemble();
   a.FormLinearSystem(ess_tdof_list, x, b, A, X, B);
   const auto t_op_end = Clock::now();
   timings.operator_assembly = ElapsedSeconds(t_op_start, t_op_end);

   Operator *A_op = A.Ptr();
   SparseMatrix *A_sp = A.Is<SparseMatrix>();
   MFEM_VERIFY(A_op != nullptr, "Failed to assemble system operator.");
   stats.matrix_nnz = (A_sp != nullptr)
                      ? static_cast<std::int64_t>(A_sp->NumNonZeroElems())
                      : 0;

   // Stage 6: Preconditioner Setup
#ifdef MFEM_USE_LAPACK
   // Keep all Kronecker-FD factor/index storage in outer scope so it strictly
   // outlives fd_solver and prec even if either stores non-owning references.
   Array<int> full_sizes_1d;
   std::vector<Array<int>> free_dofs_1d;
   Array<int> tensor_to_tdof;
   std::vector<DenseMatrix> eigvecs;
   std::vector<Vector> eigvals;
   Array<int> id_lex2glob;
   std::unique_ptr<FastDiagonalizationSolver> fd_solver;
#endif
   std::unique_ptr<Solver> prec;

   if (cfg.prec == "jacobi")
   {
      MFEM_VERIFY(A_sp != nullptr,
                  "Preconditioner 'jacobi' requires an explicit SparseMatrix "
                  "system operator.");
      const auto t_prec_start = Clock::now();
      prec = std::make_unique<DSmoother>(*A_sp);
      const auto t_prec_end = Clock::now();
      timings.prec_setup_total = ElapsedSeconds(t_prec_start, t_prec_end);
   }
   else if (cfg.prec == "gs")
   {
      MFEM_VERIFY(A_sp != nullptr,
                  "Preconditioner 'gs' requires an explicit SparseMatrix "
                  "system operator.");
      const auto t_prec_start = Clock::now();
      // Explicit type = 0 (symmetric Gauss-Seidel) for CG / MINRES symmetry.
      prec = std::make_unique<GSSmoother>(*A_sp, 0);
      const auto t_prec_end = Clock::now();
      timings.prec_setup_total = ElapsedSeconds(t_prec_start, t_prec_end);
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

      const auto t_uni_start = Clock::now();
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
         // Non-separable or rational NURBS patch: assemble univariate 1D
         // B-spline factors on a parametric-domain Greville proxy mesh.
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
      const auto t_uni_end = Clock::now();
      timings.prec_univariate_assembly =
         ElapsedSeconds(t_uni_start, t_uni_end);

      stats.full_sizes_1d.resize(static_cast<size_t>(dim));
      stats.free_sizes_1d.resize(static_cast<size_t>(dim));
      const int *fs_ptr = full_sizes_1d.HostRead();
      for (int d = 0; d < dim; ++d)
      {
         const size_t du = static_cast<size_t>(d);
         stats.full_sizes_1d[du] = fs_ptr[d];
         stats.free_sizes_1d[du] = K_free[du].Height();
      }

      eigvecs.resize(static_cast<size_t>(dim));
      eigvals.resize(static_cast<size_t>(dim));
      const auto t_eig_start = Clock::now();
      for (int d = 0; d < dim; ++d)
      {
         const size_t du = static_cast<size_t>(d);
         const int n_d = K_free[du].Height();
         eigvals[du].SetSize(n_d);
         eigvecs[du].SetSize(n_d, n_d);
         const BandMatrix K_band(K_free[du]);
         const BandMatrix M_band(M_free[du]);
         K_band.Eigensystem(M_band, eigvals[du], eigvecs[du]);
      }
      const auto t_eig_end = Clock::now();
      timings.prec_eigendecomp = ElapsedSeconds(t_eig_start, t_eig_end);

      for (int d = 0; d < dim; ++d)
      {
         const size_t du = static_cast<size_t>(d);
         const int n_d = K_free[du].Height();
         MFEM_VERIFY(eigvals[du].Size() == n_d &&
                     eigvecs[du].Height() == n_d &&
                     eigvecs[du].Width() == n_d,
                     "Invalid eigensystem dimensions along axis " << d << ".");
         const real_t *ev_ptr = eigvals[du].HostRead();
         for (int i = 0; i < n_d; ++i)
         {
            MFEM_VERIFY(std::isfinite(static_cast<double>(ev_ptr[i])) &&
                        ev_ptr[i] > real_t(0.0),
                        "Non-positive or non-finite 1D eigenvalue ("
                        << ev_ptr[i] << ") along axis " << d << ".");
         }
      }

      const auto t_fd_start = Clock::now();
      const int nx = eigvecs[0].Height();
      const int ny = eigvecs[1].Height();
      const int n_free = nx * ny;
      id_lex2glob.SetSize(n_free);
      int *id_ptr = id_lex2glob.HostWrite();
      for (int i = 0; i < n_free; ++i)
      {
         id_ptr[i] = i;
      }
      // 2D Laplacian is M_y (x) K_x + K_y (x) M_x => alpha = 1.0, beta = 1.0.
      fd_solver = std::make_unique<FastDiagonalizationSolver>(
                     eigvecs[0], eigvals[0], eigvecs[1], eigvals[1],
                     1.0, 1.0, id_lex2glob, n_free);
      prec = std::make_unique<KroneckerPreconditioner>(
                stats.num_tdofs, ess_tdof_list, full_sizes_1d,
                free_dofs_1d, tensor_to_tdof, *fd_solver);
      const auto t_fd_end = Clock::now();
      timings.prec_fd_construct = ElapsedSeconds(t_fd_start, t_fd_end);

      timings.prec_setup_total = timings.prec_univariate_assembly
                                 + timings.prec_eigendecomp
                                 + timings.prec_fd_construct;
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
      auto gmres = std::make_unique<GMRESSolver>();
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
   timings.solve_repeats.reserve(static_cast<size_t>(cfg.repeats));
   for (int rep = 0; rep < cfg.repeats; ++rep)
   {
      X = X_init;
      const auto t_solve_start = Clock::now();
      solver->Mult(B, X);
      const auto t_solve_end = Clock::now();
      timings.solve_repeats.push_back(
         ElapsedSeconds(t_solve_start, t_solve_end));
   }

   conv.converged = (solver->GetConverged() != 0);
   conv.iterations = solver->GetNumIterations();
   conv.initial_norm = static_cast<double>(solver->GetInitialNorm());
   conv.final_norm = static_cast<double>(solver->GetFinalNorm());
   if (conv.iterations > 0 && conv.initial_norm > 0.0 && conv.final_norm > 0.0)
   {
      conv.avg_reduction_factor =
         std::pow(conv.final_norm / conv.initial_norm,
                  1.0 / static_cast<double>(conv.iterations));
   }

   a.RecoverFEMSolution(X, b, x);

   timings.solve = ComputeMedian(timings.solve_repeats);
   timings.solve_per_iter = (conv.iterations > 0)
                            ? (timings.solve /
                               static_cast<double>(conv.iterations))
                            : 0.0;
   timings.total = timings.mesh_load
                   + timings.refinement
                   + timings.fespace_setup
                   + timings.operator_assembly
                   + timings.rhs_assembly
                   + timings.prec_setup_total
                   + timings.solve;

   // Stage 8: System Memory Capture (prior to untimed residual / verification)
   const std::int64_t peak_rss_kb = GetPeakRssKB();

   // Separate untimed residual-recording pass so monitor overhead never skews
   // benchmark solve timings.
   if (cfg.record_residuals)
   {
      Vector X_mon(X_init);
      recorder.Reset();
      solver->SetPrintLevel(-1);
      solver->SetMonitor(recorder);
      solver->Mult(B, X_mon);
      conv.residual_history = recorder.history;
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
      verif.prec_stale_y_err = static_cast<double>(diff.Norml2()) / pu_norm;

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
      verif.prec_sym_err = std::abs(pu_dot_v - u_dot_pv) / sym_scale;
      verif.executed = true;

      if (!cfg.quiet)
      {
         mfem::out << "Verification: prec_stale_y_err="
                   << verif.prec_stale_y_err
                   << " prec_sym_err=" << verif.prec_sym_err << '\n';
      }
   }

   if (!cfg.quiet)
   {
      mfem::out << "solver=" << cfg.solver
                << " prec=" << cfg.prec
                << " converged=" << (conv.converged ? 1 : 0)
                << " iterations=" << conv.iterations
                << " final_norm=" << conv.final_norm
                << " solve_sec=" << timings.solve << '\n';
   }

   if (!cfg.out_file.empty())
   {
      std::ofstream ofs(cfg.out_file, std::ios::out | std::ios::binary);
      MFEM_VERIFY(ofs.is_open(),
                  "Failed to open JSON output file '" << cfg.out_file << "'.");
      WriteJsonReport(ofs, cfg, stats, timings, conv, verif, peak_rss_kb);
      ofs.flush();
      MFEM_VERIFY(ofs.good(),
                  "Failed while writing or flushing JSON output file '"
                  << cfg.out_file << "'.");
   }

   return 0;
}
