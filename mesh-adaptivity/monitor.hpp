#pragma once

#include "mfem.hpp"

namespace adaptivity {

    enum class MonitorType { Gradient, ExactError, RecoveredHessian, ZZ };

    struct MonitorOptions
    {
        MonitorType type = MonitorType::Gradient;
        double alpha = 1.0;
    };

    // Both fields are scalar P1 on the same affine triangular mesh.
    // Supply exact_solution for ExactError only.
    void ComputeMonitor(
        mfem::Mesh& mesh,
        const mfem::GridFunction& u,
        mfem::GridFunction& monitor,
        const MonitorOptions& options = {},
        mfem::Coefficient* exact_solution = nullptr
    );

}
