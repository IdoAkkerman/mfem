#include "monitor.hpp"
#include <cmath>

namespace adaptivity {

void ComputeMonitor(
    mfem::Mesh& mesh,
    const mfem::GridFunction& u,
    mfem::GridFunction& monitor
) {
    const double alpha = 1.0;

    const int num_elements = mesh.GetNE();
    const int num_vertices = mesh.GetNV();

    // Gather the weighted monitor values and areas at each vertex.
    mfem::Vector weighted_sum(num_vertices);
    mfem::Vector area_sum(num_vertices);

    weighted_sum = 0.0;
    area_sum = 0.0;

    mfem::Vector gradient(mesh.SpaceDimension());
    mfem::Array<int> vertices;
    mfem::Array<int> dofs;

    // Compute the monitor on each element.
    for (int e = 0; e < num_elements; e++) {

        mfem::ElementTransformation* T =
            mesh.GetElementTransformation(e);

        const mfem::IntegrationPoint& center =
            mfem::Geometries.GetCenter(
                mesh.GetElementBaseGeometry(e)
            );

        T->SetIntPoint(&center);
        u.GetGradient(*T, gradient);

        const double element_monitor =
            std::hypot(1.0, std::sqrt(alpha) * gradient.Norml2());

        const double area = mesh.GetElementVolume(e);

        // Accumulate contributions to adjacent vertices.
        mesh.GetElementVertices(e, vertices);

        for (int j = 0; j < vertices.Size(); j++) {

            const int v = vertices[j];

            weighted_sum(v) += area * element_monitor;
            area_sum(v) += area;
        }
    }

    // Assign the averaged values to the P1 monitor.
    for (int v = 0; v < num_vertices; v++) {

        monitor.FESpace()->GetVertexDofs(v, dofs);

        MFEM_VERIFY(dofs.Size() == 1,
                    "Expected a scalar P1 monitor space.");

        MFEM_VERIFY(area_sum(v) > 0.0,
                    "Vertex has no positive adjacent element area.");

        monitor(dofs[0]) = weighted_sum(v) / area_sum(v);
    }
}

}