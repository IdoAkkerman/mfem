#include "mesh_utils.hpp"
#include <iostream>
#include <cmath>
#include <string>

namespace adaptivity
{
//=======Helper function 1==============
    static double Coordinate(
    const mfem::Vector &nodes,
    const mfem::FiniteElementSpace &nodal_fes,
    int vertex,
    int component)
{
    mfem::Array<int> dofs;

    nodal_fes.GetVertexDofs(vertex, dofs);

    int index = nodal_fes.DofToVDof(
        dofs[0], component);

    return nodes[index];
}

//=======Helper function 2==============
static double TriangleDeterminant(
    const mfem::Vector &nodes,
    const mfem::FiniteElementSpace &nodal_fes,
    const mfem::Array<int> &vertices)
{
    double x0 = Coordinate(nodes, nodal_fes, vertices[0], 0);
    double y0 = Coordinate(nodes, nodal_fes, vertices[0], 1);

    double x1 = Coordinate(nodes, nodal_fes, vertices[1], 0);
    double y1 = Coordinate(nodes, nodal_fes, vertices[1], 1);

    double x2 = Coordinate(nodes, nodal_fes, vertices[2], 0);
    double y2 = Coordinate(nodes, nodal_fes, vertices[2], 1);

    return (x1 - x0) * (y2 - y0)
         - (x2 - x0) * (y1 - y0);
}

//=======Main function 1==============

bool ValidateMesh(
    const mfem::Mesh &mesh,
    const mfem::Vector &new_nodes)
{
    // Numerical safety parameters.
    const double min_area_ratio = 0.05;
    const double min_det = 1e-12;

    // 1. Check mesh dimension and nodal geometry.
    if (mesh.Dimension() != 2 ||
        mesh.SpaceDimension() != 2 ||
        mesh.GetNodes() == nullptr)
    {
        return false;
    }

    const mfem::FiniteElementSpace *nodal_fes =
        mesh.GetNodalFESpace();

    if (nodal_fes == nullptr ||
        nodal_fes->GetVDim() != 2 ||
        nodal_fes->GetNDofs() != mesh.GetNV())
    {
        return false;
    }

    // 2. Obtain the current mesh coordinates.
    mfem::Vector old_nodes;
    mesh.GetNodes(old_nodes);

    // Check candidate vector size.
    if (new_nodes.Size() != old_nodes.Size())
    {
        return false;
    }

    // 3. Check that all coordinates are finite.
    for (int i = 0; i < new_nodes.Size(); i++)
    {
        if (!std::isfinite(new_nodes[i]))
        {
            return false;
        }
    }

    // 4. Check fixed boundary vertices.
    mfem::Array<int> boundary_vertices;

    for (int i = 0; i < mesh.GetNBE(); i++)
    {
        mesh.GetBdrElementVertices(
            i, boundary_vertices);

        for (int j = 0; j < boundary_vertices.Size(); j++)
        {
            int vertex = boundary_vertices[j];

            for (int d = 0; d < 2; d++)
            {
                double old_value = Coordinate(
                    old_nodes, *nodal_fes, vertex, d);

                double new_value = Coordinate(
                    new_nodes, *nodal_fes, vertex, d);

                if (new_value != old_value)
                {
                    return false;
                }
            }
        }
    }

    // 5. Check every triangular element.
    mfem::Array<int> vertices;

    for (int i = 0; i < mesh.GetNE(); i++)
    {
        mesh.GetElementVertices(i, vertices);

        // Only triangular elements are supported.
        if (vertices.Size() != 3 ||
            nodal_fes->GetFE(i)->GetOrder() != 1)
        {
            return false;
        }

        double old_det = TriangleDeterminant(
            old_nodes, *nodal_fes, vertices);

        double new_det = TriangleDeterminant(
            new_nodes, *nodal_fes, vertices);

        // Check for invalid determinants.
        if (!std::isfinite(old_det) ||
            !std::isfinite(new_det))
        {
            return false;
        }

        // Reject inverted or collapsed elements.
        if (old_det <= min_det ||
            new_det <= min_det)
        {
            return false;
        }

        // Reject excessive element compression.
        if (new_det < min_area_ratio * old_det)
        {
            return false;
        }
    }

    // All checks have passed.
    return true;
}

//=======Main function 2==============

bool UpdateMesh(
    mfem::Mesh &mesh,
    const mfem::Vector &new_nodes)
{
    // Store the original coordinates.
    mfem::Vector old_nodes;
    mesh.GetNodes(old_nodes);

    // Reject incorrect vector sizes.
    if (new_nodes.Size() != old_nodes.Size())
    {
        return false;
    }

    // Ensure the original mesh is valid.
    if (!ValidateMesh(mesh, old_nodes))
    {
        return false;
    }

    // Reject non-finite proposed coordinates.
    for (int i = 0; i < new_nodes.Size(); i++)
    {
        if (!std::isfinite(new_nodes[i]))
        {
            return false;
        }
    }

    // Reject proposals that move boundary nodes.
    const mfem::FiniteElementSpace *nodal_fes =
        mesh.GetNodalFESpace();

    mfem::Array<int> vertices;

    for (int i = 0; i < mesh.GetNBE(); i++)
    {
        mesh.GetBdrElementVertices(i, vertices);

        for (int j = 0; j < vertices.Size(); j++)
        {
            for (int d = 0; d < 2; d++)
            {
                if (Coordinate(new_nodes, *nodal_fes, vertices[j], d)
                    != Coordinate(old_nodes, *nodal_fes, vertices[j], d))
                {
                    std::cout << "Boundary movement rejected.\n";
                    return false;
                }
            }
        }
    }

    double alpha = 1.0;
    const int max_attempts = 12;

    // Attempt progressively smaller movements.
    for (int attempt = 0; attempt < max_attempts; attempt++)
    {
        mfem::Vector trial_nodes(old_nodes.Size());

        double max_displacement = 0.0;

        for (int i = 0; i < old_nodes.Size(); i++)
        {
            trial_nodes[i] = old_nodes[i]
                + alpha * (new_nodes[i] - old_nodes[i]);

            double displacement =
                std::abs(trial_nodes[i] - old_nodes[i]);

            if (displacement > max_displacement)
            {
                max_displacement = displacement;
            }
        }

        // Do not accept effectively unchanged meshes.
        if (max_displacement <= 1e-12)
        {
            return false;
        }

        // Check the trial mesh before modifying it.
        if (ValidateMesh(mesh, trial_nodes))
        {
            mesh.SetNodes(trial_nodes);

            // Clear cached geometry data in MFEM 4.1.
            mesh.DeleteGeometricFactors();

            std::cout << "Mesh update accepted.\n";
            std::cout << "Alpha = " << alpha << "\n";

            return true;
        }

        // Reduce the step size.
        alpha *= 0.5;
    }

    // No acceptable movement was found.
    std::cout << "Mesh update rejected.\n";

    return false;
}

//=======Main function 3==============

void ExportResults(
    mfem::Mesh &mesh,
    mfem::GridFunction &u,
    int cycle)
{
    std::string name =
        "Adaptivity_cycle_" + std::to_string(cycle);

    mfem::VisItDataCollection dc(name, &mesh);

    // main() owns the mesh and solution.
    dc.SetOwnData(false);

    // Register the numerical solution.
    dc.RegisterField("solution", &u);

    // Set the adaptation cycle.
    dc.SetCycle(cycle);

    // Save the mesh and solution.
    dc.Save();

    if (dc.Error() == mfem::DataCollection::NO_ERROR)
    {
        std::cout << "Results saved for cycle "
                  << cycle << "\n";
    }
    else
    {
        std::cerr << "Failed to save cycle "
                  << cycle << "\n";
    }
}

}
