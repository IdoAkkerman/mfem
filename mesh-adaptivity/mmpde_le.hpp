#include "mfem.hpp"
#include <limits>

namespace adaptivity
{
    // elasticity mesh motion with one solve
    bool ComputeNewNodes(mfem::Mesh& mesh, mfem::Mesh& ref_mesh, const mfem::GridFunction& monitor, double force_scale, mfem::Vector& new_nodes);

    // full loop
    bool SolvePoissonAdaptive(mfem::Mesh& mesh, mfem::Coefficient& f, mfem::Coefficient& g, mfem::Coefficient& kappa, int num_cycles, double force_scale, mfem::Vector& u_nodal, double lambda = std::numeric_limits<double>::quiet_NaN(), double mu = std::numeric_limits<double>::quiet_NaN());
}
