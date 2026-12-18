#include "mfem.hpp"

namespace adaptivity {

void ComputeMonitor(const mfem::GridFunction &u, mfem::FiniteElementSpace &sfes, double alpha, double power, mfem::GridFunction &m);

}
