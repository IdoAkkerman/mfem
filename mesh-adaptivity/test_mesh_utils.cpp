#include "mesh_utils.hpp"
#include <cmath>
#include <iostream>
#include <limits>

namespace
{
int failures = 0;
void Check(bool ok, const char *name)
{
    std::cout << (ok ? "[PASS] " : "[FAIL] ") << name << '\n';
    if (!ok) { ++failures; }
}

bool SameNodes(const mfem::Mesh &mesh, const mfem::Vector &expected)
{
    mfem::Vector current;
    mesh.GetNodes(current);
    if (current.Size() != expected.Size()) { return false; }
    for (int i = 0; i < current.Size(); ++i)
    {
        if (current[i] != expected[i]) { return false; }
    }
    return true;
}

void RunTests(int ordering, bool nodal)
{
    using namespace adaptivity;
    mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
    2, 2, mfem::Element::TRIANGLE,
    true, 1.0, 1.0);
    if (nodal) { mesh.SetCurvature(1, false, 2, ordering); }
    mfem::Vector x0;
    mesh.GetNodes(x0);
    const mfem::FiniteElementSpace *fes = mesh.GetNodalFESpace();
    auto index = [&](int v, int d)
    {
        if (!fes) { return d * mesh.GetNV() + v; }
        mfem::Array<int> dofs;
        fes->GetVertexDofs(v, dofs);
        return fes->DofToVDof(dofs[0], d);
    };
    int center = -1, corner = -1;
    for (int v = 0; v < mesh.GetNV(); ++v)
    {
        const double x = x0[index(v, 0)], y = x0[index(v, 1)];
        if (x == 0.5 && y == 0.5) { center = v; }
        if (x == 0.0 && y == 0.0) { corner = v; }
    }
    Check(center >= 0 && corner >= 0, "test mesh has expected vertices");
    if (center < 0 || corner < 0) { return; }
    const int ix = index(center, 0);
    MeshUpdateOptions options;
    options.verbose = false;
    MeshUpdateResult report;
    MeshQuality quality;
    Check(ValidateMesh(mesh, x0), "original mesh valid");
    Check(ComputeMeshQuality(mesh, quality) &&
          std::abs(quality.total_area - 1.0) < 1e-12 &&
          std::abs(quality.min_angle_deg - 45.0) < 1e-10 &&
          std::abs(quality.min_shape_quality - std::sqrt(3.0)/2.0) < 1e-12,
          "quality of regular right triangles");
    mfem::Vector det;
    Check(ComputeElementDeterminants(mesh, det) && det.Size() == mesh.GetNE() &&
          std::abs(det.Min() - 0.25) < 1e-12, "per-element signed determinant");

    mfem::Vector bad(x0);
    bad[ix] = 1.5;
    Check(!ValidateMesh(mesh, bad) && SameNodes(mesh, x0), "inversion rejected without mutation");
    mfem::Vector collapsed(x0);
    collapsed[ix] = 1.0;
    Check(!ValidateMesh(mesh, collapsed), "collapsed element rejected");

    options.max_attempts = 2;
    Check(!UpdateMesh(mesh, bad, options, &report) && report.attempts == 2 &&
          !report.accepted && report.accepted_step == 0.0 && SameNodes(mesh, x0),
          "exhausted backtracking leaves original mesh unchanged");
    options.max_attempts = 3;
    Check(UpdateMesh(mesh, bad, options, &report) && report.accepted &&
          report.attempts == 3 && report.accepted_step == 0.25,
          "backtracking accepts the quarter step");
    mfem::Vector expected(x0);
    expected[ix] = 0.75;
    Check(SameNodes(mesh, expected), "applied coordinates match reported step");
    Check(ComputeMeshQuality(mesh, quality) && std::abs(quality.total_area - 1.0) < 1e-12,
          "accepted movement preserves domain area");
    mesh.SetNodes(x0);
    mesh.DeleteGeometricFactors();

    mfem::Vector small(x0);
    small[ix] = 0.55;
    Check(UpdateMesh(mesh, small, options, &report) && report.attempts == 1 &&
          report.accepted_step == 1.0 && SameNodes(mesh, small), "valid full step accepted");
    mesh.SetNodes(x0);
    mesh.DeleteGeometricFactors();

    mfem::Vector boundary(x0);
    boundary[index(corner, 0)] += 0.01;
    Check(!UpdateMesh(mesh, boundary, options, &report) && report.attempts == 0 &&
          SameNodes(mesh, x0), "boundary movement rejected before backtracking");
    mfem::Vector nan(x0);
    nan[ix] = std::numeric_limits<double>::quiet_NaN();
    Check(!UpdateMesh(mesh, nan, options, &report) && SameNodes(mesh, x0), "NaN rejected");
    mfem::Vector inf(x0);
    inf[ix] = std::numeric_limits<double>::infinity();
    Check(!UpdateMesh(mesh, inf, options, &report) && SameNodes(mesh, x0), "infinity rejected");
    mfem::Vector wrong(1);
    Check(!UpdateMesh(mesh, wrong, options, &report) && SameNodes(mesh, x0), "wrong size rejected");
    Check(!UpdateMesh(mesh, x0, options, &report) && SameNodes(mesh, x0), "zero movement rejected");
    options.reduction_factor = 1.0;
    Check(!UpdateMesh(mesh, small, options, &report) && SameNodes(mesh, x0), "invalid settings rejected");

    options.reduction_factor = 0.25;
    options.max_attempts = 2;
    Check(UpdateMesh(mesh, bad, options, &report) && report.attempts == 2 &&
          report.accepted_step == 0.25 && SameNodes(mesh, expected),
          "custom reduction factor is used");
    mesh.SetNodes(x0);
    mesh.DeleteGeometricFactors();
    options.initial_step = 0.5;
    options.min_displacement = 0.1;
    Check(!UpdateMesh(mesh, small, options, &report) && SameNodes(mesh, x0),
          "custom minimum displacement is used");
    options.min_displacement = 1e-12;
    Check(UpdateMesh(mesh, small, options, &report) && report.accepted_step == 0.5,
          "custom initial step is used");
    mesh.SetNodes(x0);
    mesh.DeleteGeometricFactors();

    MeshValidationOptions validation;
    validation.min_det = 0.3;
    Check(!ValidateMesh(mesh, x0, validation), "custom determinant floor is used");
    validation.min_det = 1e-12;
    mfem::Vector thin(x0);
    thin[ix] = 0.99;
    Check(!ValidateMesh(mesh, thin, validation), "default compression threshold rejects thin element");
    validation.min_area_ratio = 0.0;
    Check(ValidateMesh(mesh, thin, validation), "relaxed compression threshold allows positive area");
    validation.min_shape_quality = 0.5;
    Check(!ValidateMesh(mesh, thin, validation), "shape threshold rejects thin element independently");
}
}

int main()
{
    std::cout << "\nP1 nodes, byVDIM\n";
    RunTests(mfem::Ordering::byVDIM, true);
    std::cout << "\nP1 nodes, byNODES\n";
    RunTests(mfem::Ordering::byNODES, true);
    std::cout << "\nVertex-only mesh\n";
    RunTests(mfem::Ordering::byNODES, false);
    std::cout << "Failures: " << failures << '\n';
    return failures == 0 ? 0 : 1;
}

