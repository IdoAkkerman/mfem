#include "mfem.hpp"

namespace adaptivity {

    void ComputeMonitor(
        mfem::Mesh& mesh,
        const mfem::GridFunction& u,
        mfem::GridFunction& monitor
    );

}
