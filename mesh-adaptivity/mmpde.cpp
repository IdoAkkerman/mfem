#include "mmpde.hpp"
#include <algorithm>
#include <cmath>
#include <vector>

// assumptions: pseudo-time relaxation with backward euler
// idx gives the position of coord d of vertex i
// recording boundary vertices
// sfes: the monitor function as a nodal field on mesh
// vfes: storage for coordinates
// loop: monitor at current node positions (unfound interior nodes left domain), linear solve, update and stop.

namespace adaptivity {

namespace {
const int kMaxSteps = 20;    // pseud-time maximum steps
const double kDt = 0.1;      // pseudo-time step size, normalized to 1
const double kTol = 1e-4;    // stop when the node updates lie below this threshold
}

bool ComputeNewNodes(mfem::Mesh& mesh,
                     mfem::Mesh& ref_mesh,
                     const mfem::GridFunction& monitor,
                     mfem::Vector& new_nodes)
{
   using namespace mfem;

   // Validation Checks
   const int NV = mesh.GetNV();
   if (mesh.Dimension() != 2 || mesh.SpaceDimension() != 2) { return false; }
   if (ref_mesh.GetNV() != NV || ref_mesh.GetNE() != mesh.GetNE()) { return false; }
   if (monitor.Size() != NV) { return false; }
   if (ref_mesh.bdr_attributes.Size() == 0) { return false; }

   const FiniteElementSpace *nfes = mesh.GetNodalFESpace();
   if (nfes && nfes->FEColl()->GetOrder() != 1) { return false; }
   auto idx = [&](int i, int d) { return nfes ? nfes->DofToVDof(i, d) : d*NV + i; };

   // copies
   Mesh phys(mesh);
   Mesh ref(ref_mesh);  

   H1_FECollection fec(1, 2);
   FiniteElementSpace sfes(&ref, &fec, 1, Ordering::byNODES);  // monitor
   FiniteElementSpace vfes(&ref, &fec, 2, Ordering::byNODES);  // coordinates
   if (sfes.GetNDofs() != NV) { return false; }

   // boundary
   Array<int> marker(ref.bdr_attributes.Max());  marker = 1;
   Array<int> ess_v, ess_s;
   vfes.GetEssentialTrueDofs(marker, ess_v);
   sfes.GetEssentialTrueDofs(marker, ess_s);
   std::vector<bool> is_bdr(NV, false);
   for (int k = 0; k < ess_s.Size(); k++) { is_bdr[ess_s[k]] = true; }

   // current coordinates
   Vector nodes;
   mesh.GetNodes(nodes);
   if (nodes.Size() != 2*NV) { return false; }
   Vector x(2*NV);
   for (int i = 0; i < NV; i++)
      for (int d = 0; d < 2; d++)
         x(vfes.DofToVDof(i, d)) = nodes(idx(i, d));

   // matrix on the reference mesh
   BilinearForm mass(&vfes);
   mass.AddDomainIntegrator(new VectorMassIntegrator);
   mass.Assemble();
   mass.Finalize();

   GridFunction w(&sfes);

   for (int step = 0; step < kMaxSteps; step++)
   {
      Vector wv(NV);
      std::vector<int> interior;
      for (int i = 0; i < NV; i++)
      {
         if (is_bdr[i]) { wv(i) = monitor(i); }
         else { interior.push_back(i); }
      }
      if (!interior.empty())
      {
         DenseMatrix pts(2, (int)interior.size());
         for (size_t k = 0; k < interior.size(); k++)
            for (int d = 0; d < 2; d++)
               pts(d, k) = x(vfes.DofToVDof(interior[k], d));

         Array<int> elem;
         Array<IntegrationPoint> ips;
         phys.FindPoints(pts, elem, ips, false);

         for (size_t k = 0; k < interior.size(); k++)
         {
            if (elem[k] < 0) { return false; }    
            Array<int> v;
            phys.GetElementVertices(elem[k], v);
            const IntegrationPoint &ip = ips[k];
            wv(interior[k]) = (1.0 - ip.x - ip.y)*monitor(v[0])
                              + ip.x*monitor(v[1]) + ip.y*monitor(v[2]);
         }
      }

      double mean = 0.0;
      for (int i = 0; i < NV; i++)
      {
         if (!std::isfinite(wv(i)) || wv(i) <= 0.0) { return false; }
         mean += wv(i);
      }
      mean /= NV;
      for (int i = 0; i < NV; i++) { w(i) = kDt * wv(i) / mean; }

      GridFunctionCoefficient wcoef(&w);
      BilinearForm a(&vfes);
      a.AddDomainIntegrator(new VectorMassIntegrator);
      a.AddDomainIntegrator(new VectorDiffusionIntegrator(wcoef));
      a.Assemble();

      Vector b(2*NV);
      mass.Mult(x, b);

      GridFunction xs(&vfes);
      xs = x;                              
      SparseMatrix A;
      Vector X, B;
      a.FormLinearSystem(ess_v, xs, b, A, X, B);

      GSSmoother prec(A);
      CGSolver cg;
      cg.SetOperator(A);
      cg.SetPreconditioner(prec);
      cg.SetRelTol(1e-12);
      cg.SetAbsTol(0.0);
      cg.SetMaxIter(1000);
      cg.SetPrintLevel(-1);
      cg.Mult(B, X);
      if (!cg.GetConverged()) { return false; }
      a.RecoverFEMSolution(X, b, xs);

      Vector dx(xs);
      dx -= x;
      x = xs;
      if (dx.Normlinf() < kTol) { break; }
   }

   mesh.GetNodes(new_nodes);
   for (int i = 0; i < NV; i++)
      for (int d = 0; d < 2; d++)
         new_nodes(idx(i, d)) = x(vfes.DofToVDof(i, d));

   return true;
}

}
