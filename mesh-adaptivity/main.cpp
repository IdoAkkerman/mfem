
#include "mfem.hpp"
#include <iostream>
#include "mesh_utils.hpp"

int main()
{
    const int nx = 10;
    const int ny = 10;
    const int dim = 2;
    const int order = 1;

    // 1. Create the initial physical mesh.
    mfem::Mesh mesh(
        nx, ny,
        mfem::Element::TRIANGLE,
        true, 1.0, 1.0);

    // 2. Define P1 nodal geometry.
    mesh.SetCurvature(
        order, false, dim, mfem::Ordering::byVDIM);

    // 3. Create the fixed reference mesh.
    mfem::Mesh reference_mesh(mesh);

    // 4. Create the finite element collection.
    mfem::H1_FECollection fec(order, dim);

    // 5. Create the finite element space.
    mfem::FiniteElementSpace fes(&mesh, &fec);

    // 6. Create the solution and monitor fields.
    mfem::GridFunction u(&fes);
    mfem::GridFunction monitor(&fes);

    u = 0.0;
    monitor = 1.0;

    // 7. Verify the physical mesh.
    std::cout << "Physical mesh:\n";
    std::cout << "Number of vertices: "
              << mesh.GetNV() << "\n";
    std::cout << "Number of elements: "
              << mesh.GetNE() << "\n";
    std::cout << "Mesh dimension: "
              << mesh.Dimension() << "\n";
    std::cout << "Boundary elements: "
              << mesh.GetNBE() << "\n";

    // 8. Verify the reference mesh.
    std::cout << "\nReference mesh:\n";
    std::cout << "Number of vertices: "
              << reference_mesh.GetNV() << "\n";
    std::cout << "Number of elements: "
              << reference_mesh.GetNE() << "\n";

    // 9. Verify the finite element objects.
    std::cout << "\nFinite element information:\n";
    std::cout << "Polynomial order: "
              << order << "\n";
    std::cout << "Degrees of freedom: "
              << fes.GetNDofs() << "\n";
    std::cout << "Solution vector size: "
              << u.Size() << "\n";
    std::cout << "Monitor vector size: "
              << monitor.Size() << "\n";
    std::cout << "Mesh coordinate vector size: "
              << mesh.GetNodes()->Size() << "\n";

// Test the mesh validation function.
mfem::Vector new_nodes;

mesh.GetNodes(new_nodes);

bool valid = adaptivity::ValidateMesh(
    mesh, new_nodes);

if (valid)
{
    std::cout << "Mesh is valid!\n";
}
else
{
    std::cout << "Mesh is invalid!\n";
}

    return 0;
}

