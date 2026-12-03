#include "mfem.hpp"

namespace adaptivity {
bool ComputeNewNodes(
   mfem::Mesh& mesh,
   mfem::Mesh& ref_mesh,
   const mfem::GridFunction& monitor,
   mfem::Vector& new_nodes);
}
