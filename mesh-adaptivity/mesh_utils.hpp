#ifndef MESH_UTILS_HPP
#define MESH_UTILS_HPP

#include "mfem.hpp"
#include <string>

namespace adaptivity
{
    // Acceptance criteria for conforming planar P1 triangular meshes.
    struct MeshValidationOptions
    {
        double min_det = 1e-12;         // Strict lower bound on signed det(J).
        double min_area_ratio = 0.05;  // New area / current area, per element.
        double min_shape_quality = 0.0; // Mean ratio in [0,1]; 0 disables gate.
    };

    struct MeshUpdateOptions
    {
        MeshValidationOptions validation;
        double initial_step = 1.0;
        double reduction_factor = 0.5;
        int max_attempts = 12;          // Includes the first trial.
        double min_displacement = 1e-12; // Absolute infinity norm.
        bool verbose = true;
    };

    struct MeshUpdateResult
    {
        bool accepted = false;
        double accepted_step = 0.0;
        int attempts = 0;
        double max_displacement = 0.0;
        std::string reason;
    };

    struct MeshQuality
    {
        double min_det = 0.0;
        double min_area = 0.0;
        double max_area = 0.0;
        double total_area = 0.0;
        double area_ratio = 0.0;       // Largest area / smallest area.
        double min_shape_quality = 0.0;
        double mean_shape_quality = 0.0;
        double min_angle_deg = 0.0;
    };

    bool ValidMeshOptions(const MeshValidationOptions &options);
    bool ValidMeshOptions(const MeshUpdateOptions &options);

    // Does not modify mesh. Coordinates must use Mesh::GetNodes layout.
    bool ValidateMesh(const mfem::Mesh &mesh,
                      const mfem::Vector &new_nodes,
                      const MeshValidationOptions &options = MeshValidationOptions(),
                      std::string *reason = nullptr);

    // Try x_trial = x_old + step * (x_proposed - x_old).
    // Rejected updates leave the mesh unchanged.
    bool UpdateMesh(mfem::Mesh &mesh,
                    const mfem::Vector &new_nodes,
                    const MeshUpdateOptions &options = MeshUpdateOptions(),
                    MeshUpdateResult *result = nullptr);

    // Measure positive-area triangles, independently of acceptance thresholds.
    // Returns false for unsupported or invalid geometry; quality is reset.
    bool ComputeMeshQuality(const mfem::Mesh &mesh, MeshQuality &quality);

    // Signed per-element Jacobians in element-index order, for diagnostics
    // or Jacobian-based stiffening. Non-positive values are NOT hidden.
    bool ComputeElementDeterminants(const mfem::Mesh &mesh, mfem::Vector &det);

    void ExportResults(mfem::Mesh &mesh, mfem::GridFunction &u, int cycle);
}

#endif

