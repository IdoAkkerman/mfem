#include "mesh_utils.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

namespace adaptivity
{
namespace
{
    // Map each vertex to its two coordinate indices.
    // Supports both MFEM nodal orderings and vertex-only meshes.
    bool CoordinateIndices(const mfem::Mesh &mesh, mfem::Array<int> &indices)
    {
        if (mesh.Dimension() != 2 || mesh.SpaceDimension() != 2 ||
            mesh.Nonconforming() || mesh.GetNE() == 0 || mesh.GetNV() == 0 ||
            mesh.GetNBE() == 0 || mesh.NURBSext != nullptr)
        {
            return false;
        }

        const int nv = mesh.GetNV();
        const mfem::FiniteElementSpace *fes = mesh.GetNodalFESpace();

        indices.SetSize(2 * nv);

        if (mesh.GetNodes() != nullptr)
        {
            if (!fes || fes->GetVDim() != 2 || fes->GetNDofs() != nv ||
                !dynamic_cast<const mfem::H1_FECollection *>(fes->FEColl()) ||
                fes->GetVSize() != 2 * nv)
            {
                return false;
            }

            mfem::Array<int> dofs;

            for (int v = 0; v < nv; ++v)
            {
                fes->GetVertexDofs(v, dofs);

                if (dofs.Size() != 1 || dofs[0] < 0 || dofs[0] >= nv)
                {
                    return false;
                }

                for (int d = 0; d < 2; ++d)
                {
                    indices[2 * v + d] = fes->DofToVDof(dofs[0], d);
                }
            }
        }
        else
        {
            for (int v = 0; v < nv; ++v)
            {
                indices[2 * v] = v;
                indices[2 * v + 1] = nv + v;
            }
        }

        for (int e = 0; e < mesh.GetNE(); ++e)
        {
            if (mesh.GetElementBaseGeometry(e) != mfem::Geometry::TRIANGLE ||
                (fes && fes->GetFE(e)->GetOrder() != 1))
            {
                return false;
            }
        }

        return true;
    }

    bool Finite(const mfem::Vector &v)
    {
        for (int i = 0; i < v.Size(); ++i)
        {
            if (!std::isfinite(v[i])) { return false; }
        }
        return true;
    }

    // Do not use absolute areas to detect orientation changes.
    struct Triangle
    {
        double x[3], y[3];

        Triangle(const mfem::Vector &nodes, const mfem::Array<int> &indices,
                 const mfem::Array<int> &vertices)
        {
            for (int j = 0; j < 3; ++j)
            {
                x[j] = nodes[indices[2 * vertices[j]]];
                y[j] = nodes[indices[2 * vertices[j] + 1]];
            }
        }

        double Determinant() const
        {
            return (x[1] - x[0]) * (y[2] - y[0])
                 - (x[2] - x[0]) * (y[1] - y[0]);
        }

        double ShapeQuality(double det) const
        {
            // q = 4*sqrt(3)*area / sum(edge_length^2), equilateral q=1.
            double sum = 0.0;
            for (int j = 0; j < 3; ++j)
            {
                const int k = (j + 1) % 3;
                const double dx = x[k] - x[j], dy = y[k] - y[j];
                sum += dx * dx + dy * dy;
            }
            if (!std::isfinite(sum) || sum <= 0.0 || det <= 0.0) { return 0.0; }
            return std::min(1.0, 2.0 * std::sqrt(3.0) * (det / sum));
        }

        double MinAngle(double det) const
        {
            double angle = std::acos(-1.0);
            for (int j = 0; j < 3; ++j)
            {
                const int k = (j + 1) % 3, l = (j + 2) % 3;
                const double dot = (x[k] - x[j]) * (x[l] - x[j])
                                 + (y[k] - y[j]) * (y[l] - y[j]);
                if (!std::isfinite(dot)) { return 0.0; }
                angle = std::min(angle, std::atan2(det, dot));
            }
            return angle * 180.0 / std::acos(-1.0);
        }
    };

    bool BoundaryFixed(const mfem::Mesh &mesh, const mfem::Array<int> &indices,
                       const mfem::Vector &old_nodes, const mfem::Vector &new_nodes)
    {
        mfem::Array<int> vertices;
        for (int b = 0; b < mesh.GetNBE(); ++b)
        {
            mesh.GetBdrElementVertices(b, vertices);
            for (int j = 0; j < vertices.Size(); ++j)
            {
                for (int d = 0; d < 2; ++d)
                {
                    const int k = indices[2 * vertices[j] + d];
                    if (old_nodes[k] != new_nodes[k]) { return false; }
                }
            }
        }
        return true;
    }

    bool Fail(std::string *reason, const std::string &message)
    {
        if (reason) { *reason = message; }
        return false;
    }

    // Shared geometric acceptance test; assumes coordinate layout is valid.
    bool CheckElements(const mfem::Mesh &mesh, const mfem::Array<int> &indices,
                       const mfem::Vector &old_nodes, const mfem::Vector &new_nodes,
                       const MeshValidationOptions &options, std::string *reason)
    {
        mfem::Array<int> vertices;
        for (int e = 0; e < mesh.GetNE(); ++e)
        {
            mesh.GetElementVertices(e, vertices);
            const Triangle old_triangle(old_nodes, indices, vertices);
            const Triangle trial(new_nodes, indices, vertices);
            const double old_det = old_triangle.Determinant();
            const double det = trial.Determinant();
            if (!std::isfinite(old_det) || old_det <= options.min_det)
            {
                return Fail(reason, "invalid current element " + std::to_string(e));
            }
            if (!std::isfinite(det) || det <= options.min_det)
            {
                return Fail(reason, "inverted or too small element " + std::to_string(e));
            }
            if (det < options.min_area_ratio * old_det)
            {
                return Fail(reason, "excessive area compression in element " + std::to_string(e));
            }
            if (options.min_shape_quality > 0.0 &&
                trial.ShapeQuality(det) < options.min_shape_quality)
            {
                return Fail(reason, "poor shape quality in element " + std::to_string(e));
            }
        }
        return true;
    }
}

bool ValidMeshOptions(const MeshValidationOptions &o)
{
    return std::isfinite(o.min_det) && o.min_det >= 0.0 &&
           std::isfinite(o.min_area_ratio) && o.min_area_ratio >= 0.0 &&
           o.min_area_ratio <= 1.0 && std::isfinite(o.min_shape_quality) &&
           o.min_shape_quality >= 0.0 && o.min_shape_quality <= 1.0;
}

bool ValidMeshOptions(const MeshUpdateOptions &o)
{
    return ValidMeshOptions(o.validation) &&
           std::isfinite(o.initial_step) && o.initial_step > 0.0 && o.initial_step <= 1.0 &&
           std::isfinite(o.reduction_factor) && o.reduction_factor > 0.0 && o.reduction_factor < 1.0 &&
           o.max_attempts > 0 && std::isfinite(o.min_displacement) && o.min_displacement >= 0.0;
}

bool ValidateMesh(const mfem::Mesh &mesh, const mfem::Vector &new_nodes,
                  const MeshValidationOptions &options, std::string *reason)
{
    if (reason) { reason->clear(); }
    if (!ValidMeshOptions(options)) { return Fail(reason, "invalid validation options"); }
    mfem::Array<int> indices;
    if (!CoordinateIndices(mesh, indices)) { return Fail(reason, "unsupported mesh geometry"); }
    mfem::Vector old_nodes;
    mesh.GetNodes(old_nodes);
    if (old_nodes.Size() != indices.Size() || new_nodes.Size() != old_nodes.Size())
    {
        return Fail(reason, "incorrect coordinate vector size");
    }
    if (!Finite(old_nodes) || !Finite(new_nodes)) { return Fail(reason, "non-finite coordinates"); }
    if (!BoundaryFixed(mesh, indices, old_nodes, new_nodes)) { return Fail(reason, "boundary movement"); }
    return CheckElements(mesh, indices, old_nodes, new_nodes, options, reason);
}

bool UpdateMesh(mfem::Mesh &mesh, const mfem::Vector &new_nodes,
                const MeshUpdateOptions &options, MeshUpdateResult *result)
{
    MeshUpdateResult local;
    MeshUpdateResult &r = result ? *result : local;
    r = MeshUpdateResult();
    auto reject = [&](const std::string &message)
    {
        r.reason = message;
        if (options.verbose) { std::cout << "Mesh update rejected: " << message << '\n'; }
        return false;
    };

    if (!ValidMeshOptions(options)) { return reject("invalid update options"); }
    mfem::Array<int> indices;
    if (!CoordinateIndices(mesh, indices)) { return reject("unsupported mesh geometry"); }
    mfem::Vector old_nodes;
    mesh.GetNodes(old_nodes);
    if (old_nodes.Size() != indices.Size() || new_nodes.Size() != old_nodes.Size())
    {
        return reject("incorrect coordinate vector size");
    }
    if (!Finite(old_nodes) || !Finite(new_nodes)) { return reject("non-finite coordinates"); }
    if (!BoundaryFixed(mesh, indices, old_nodes, new_nodes)) { return reject("boundary movement"); }

    // A poor-shaped but positive current mesh may be improved by a proposal.
    MeshValidationOptions baseline = options.validation;
    baseline.min_shape_quality = 0.0;
    std::string why;
    if (!CheckElements(mesh, indices, old_nodes, old_nodes, baseline, &why))
    {
        return reject(why);
    }

    mfem::Vector trial(old_nodes.Size());
    double step = options.initial_step;
    for (int attempt = 0; attempt < options.max_attempts; ++attempt)
    {
        ++r.attempts;
        double max_disp = 0.0;
        for (int i = 0; i < old_nodes.Size(); ++i)
        {
            // Preserve fixed coordinates exactly, including at a full step.
            trial[i] = (step == 1.0) ? new_nodes[i]
                       : old_nodes[i] + step * (new_nodes[i] - old_nodes[i]);
            max_disp = std::max(max_disp, std::abs(double(trial[i]) - double(old_nodes[i])));
        }
        if (Finite(trial) && std::isfinite(max_disp))
        {
            if (max_disp <= options.min_displacement)
            {
                return reject("movement below minimum displacement");
            }
            if (CheckElements(mesh, indices, old_nodes, trial, options.validation, &why))
            {
                // No mesh mutation has happened before this point.
                mesh.SetNodes(trial);
                mesh.DeleteGeometricFactors();
                r.accepted = true;
                r.accepted_step = step;
                r.max_displacement = max_disp;
                r.reason = "accepted";
                if (options.verbose)
                {
                    std::cout << "Mesh update accepted. Step = " << step
                              << ", attempts = " << r.attempts << '\n';
                }
                return true;
            }
        }
        else { why = "non-finite trial coordinates or displacement"; }
        if (options.verbose)
        {
            std::cout << "Step " << step << " rejected: " << why << '\n';
        }
        step *= options.reduction_factor;
    }
    return reject("no acceptable step: " + why);
}

bool ComputeElementDeterminants(const mfem::Mesh &mesh, mfem::Vector &det)
{
    det.SetSize(0);
    mfem::Array<int> indices, vertices;
    if (!CoordinateIndices(mesh, indices)) { return false; }
    mfem::Vector nodes;
    mesh.GetNodes(nodes);
    if (nodes.Size() != indices.Size() || !Finite(nodes)) { return false; }
    mfem::Vector values(mesh.GetNE());
    for (int e = 0; e < mesh.GetNE(); ++e)
    {
        mesh.GetElementVertices(e, vertices);
        values[e] = Triangle(nodes, indices, vertices).Determinant();
        if (!std::isfinite(values[e])) { return false; }
    }
    det = values;
    return true;
}

bool ComputeMeshQuality(const mfem::Mesh &mesh, MeshQuality &quality)
{
    quality = MeshQuality();
    mfem::Array<int> indices, vertices;
    if (!CoordinateIndices(mesh, indices)) { return false; }
    mfem::Vector nodes;
    mesh.GetNodes(nodes);
    if (nodes.Size() != indices.Size() || !Finite(nodes)) { return false; }

    MeshQuality q;
    q.min_det = q.min_area = std::numeric_limits<double>::infinity();
    q.min_shape_quality = 1.0;
    q.min_angle_deg = 180.0;
    for (int e = 0; e < mesh.GetNE(); ++e)
    {
        mesh.GetElementVertices(e, vertices);
        const Triangle t(nodes, indices, vertices);
        const double det = t.Determinant();
        if (!std::isfinite(det) || det <= 0.0) { return false; }
        const double area = 0.5 * det;
        const double shape = t.ShapeQuality(det);
        const double angle = t.MinAngle(det);
        if (area <= 0.0 || shape <= 0.0 || angle <= 0.0) { return false; }
        q.min_det = std::min(q.min_det, det);
        q.min_area = std::min(q.min_area, area);
        q.max_area = std::max(q.max_area, area);
        q.total_area += area;
        q.min_shape_quality = std::min(q.min_shape_quality, shape);
        q.mean_shape_quality += shape;
        q.min_angle_deg = std::min(q.min_angle_deg, angle);
    }
    q.area_ratio = q.max_area / q.min_area;
    q.mean_shape_quality /= mesh.GetNE();
    if (!std::isfinite(q.total_area) || !std::isfinite(q.area_ratio)) { return false; }
    quality = q;
    return true;
}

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

