#include "mfem.hpp"

namespace adaptivity {
/*
* Mesh movement through linear elasticity on the reference mesh.
* The mesh moves nodes towards xi + displacement, whereas boundary nodes slide along boundary faces (except corners).
*/
class ElasticityMover {
public:
   ElasticityMover(mfem::Mesh &mesh, double lambda, double mu);

   // monitor: nodal values, same dof numbering as the mesh nodes.
   // Solves for the target positions; returns max |x_target - x_current|.
   double ComputeTarget(const mfem::Vector &monitor);

   // x <- x + omega (x_target - x). omega starts at omega0 and is halved until min(detJ / detJ_ref) >= min_det_ratio. Returns omega, or 0 (mesh left unchanged) if no applicable step was found.
   double Apply(double omega0, double min_det_ratio, int max_backtracks);

   // min over elements, quadrature points and corners of detJ / detJ_reference.
   double MinDetRatio();

private:
   void BuildBoundaryConstraints();

   mfem::Mesh &mesh_;
   mfem::Mesh ref_;
   double lambda_, mu_;
   mfem::FiniteElementSpace *vfes_;   // vector space of ref_
   mfem::FiniteElementSpace sfes_;    // scalar space on ref_
   mfem::GridFunction d_;             // total displacement
   mfem::GridFunction a_ref_;         // nodal reference element area
   mfem::Vector x_ref_, x_target_;
   double volume_ = 0.0;
   mfem::Array<int> ess_;             // constrained displacement components
};

}
