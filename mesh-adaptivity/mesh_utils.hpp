
#ifndef MESH_UTILS_HPP
#define MESH_UTILS_HPP

#include "mfem.hpp"

namespace adaptivity
{
    bool ValidateMesh(
        const mfem::Mesh &mesh,
        const mfem::Vector &new_nodes);

    bool UpdateMesh(
        mfem::Mesh &mesh,
        const mfem::Vector &new_nodes);

    void ExportResults(
        mfem::Mesh &mesh,
        mfem::GridFunction &u,
        int cycle);
}

#endif

