#include "mmpde_le.hpp"
#include "poisson.hpp"
#include "monitor.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>

// enables checks
const bool kEnableChecks = true;

namespace adaptivity
{

namespace {

    // constants
    const double kYoung = 1.0;         // Young's modulus
    const double kPoissonRatio = 0.3;
    const double kCgRelTol = 1e-10;
    const int kCgMaxIter = 5000;
    const int kMaxBacktracks = 4;      // halvings of force_scale if the move fails


    // helper: position of component comp of vertex in a byNODES vector
    int VIndex(int vertex, int comp, int nv) {
        return comp * nv + vertex;
    }


    // helper: mesh must be 2D, planar, with linear geometry
    bool IsSupportedMesh(const mfem::Mesh& mesh) {
        if (mesh.Dimension() != 2 || mesh.SpaceDimension() != 2) { return false; }
        const mfem::FiniteElementSpace* nodal = mesh.GetNodalFESpace();
        if (nodal != nullptr && nodal->FEColl()->GetOrder() != 1) { return false; }
        return true;
    }


    // helper: read vertex coordinates into a byNODES vector
    void GetCoordinates(const mfem::Mesh& mesh, mfem::Vector& x) {
        const int nv = mesh.GetNV();
        const mfem::GridFunction* nodes = mesh.GetNodes();
        x.SetSize(2 * nv);
        for (int i = 0; i < nv; i++) {
            for (int d = 0; d < 2; d++) {
                if (nodes != nullptr) {
                    x(VIndex(i, d, nv)) = (*nodes)(nodes->FESpace()->DofToVDof(i, d));
                }
                else {
                    x(VIndex(i, d, nv)) = mesh.GetVertex(i)[d];
                }
            }
        }
    }


    // helper: write a byNODES vector back into the mesh
    void SetCoordinates(mfem::Mesh& mesh, const mfem::Vector& x) {
        const int nv = mesh.GetNV();
        mfem::GridFunction* nodes = mesh.GetNodes();
        for (int i = 0; i < nv; i++) {
            for (int d = 0; d < 2; d++) {
                if (nodes != nullptr) {
                    (*nodes)(nodes->FESpace()->DofToVDof(i, d)) = x(VIndex(i, d, nv));
                }
                else {
                    mesh.GetVertex(i)[d] = x(VIndex(i, d, nv));
                }
            }
        }
    }


    // helper: dofs on the whole boundary (serial: true dofs equal dofs)
    void GetBoundaryDofs(mfem::FiniteElementSpace& fes, mfem::Array<int>& dofs) {
        mfem::Array<int> marker(fes.GetMesh()->bdr_attributes.Max());
        marker = 1;
        fes.GetEssentialTrueDofs(marker, dofs);
    }


    // helper: CG with Gauss-Seidel preconditioner for an SPD system
    bool SolveSPD(const mfem::SparseMatrix& A, const mfem::Vector& B, mfem::Vector& X) {
        mfem::GSSmoother prec(A);
        mfem::CGSolver cg;
        cg.SetOperator(A);
        cg.SetPreconditioner(prec);
        cg.SetRelTol(kCgRelTol);
        cg.SetAbsTol(0.0);
        cg.SetMaxIter(kCgMaxIter);
        cg.SetPrintLevel(-1);
        cg.Mult(B, X);
        return cg.GetConverged();
    }


    // helper: number of elements with non-positive Jacobian determinant
    int CountInvertedElements(mfem::Mesh& mesh) {
        int count = 0;
        for (int e = 0; e < mesh.GetNE(); e++) {
            mfem::ElementTransformation* tr = mesh.GetElementTransformation(e);
            const mfem::IntegrationPoint& center =
                mfem::Geometries.GetCenter(mesh.GetElementBaseGeometry(e));
            tr->SetIntPoint(&center);
            if (tr->Weight() <= 0.0) { count++; }
        }
        return count;
    }


    // helper: largest displacement of a boundary node relative to the reference
    double MaxBoundaryShift(const mfem::Mesh& mesh, const mfem::Mesh& ref_mesh) {
        mfem::Vector x, xi;
        GetCoordinates(mesh, x);
        GetCoordinates(ref_mesh, xi);
        const int nv = mesh.GetNV();

        double shift = 0.0;
        mfem::Array<int> verts;
        for (int be = 0; be < mesh.GetNBE(); be++) {
            mesh.GetBdrElementVertices(be, verts);
            for (int j = 0; j < verts.Size(); j++) {
                for (int d = 0; d < 2; d++) {
                    const int k = VIndex(verts[j], d, nv);
                    shift = std::max(shift, std::abs(x(k) - xi(k)));
                }
            }
        }
        return shift;
    }


    // check: mesh validity (printed only when kEnableChecks is true)
    void ReportMeshValidity(mfem::Mesh& mesh, const mfem::Mesh& ref_mesh, const char* label) {
        if (!kEnableChecks) { return; }

        double min_area = mesh.GetElementVolume(0);
        double max_area = min_area;
        for (int e = 1; e < mesh.GetNE(); e++) {
            const double area = mesh.GetElementVolume(e);
            min_area = std::min(min_area, area);
            max_area = std::max(max_area, area);
        }

        std::cout << std::setprecision(6)
            << "[check] mesh (" << label << "): "
            << "inverted = " << CountInvertedElements(mesh)
            << ", min area = " << min_area
            << ", max area = " << max_area
            << ", boundary shift = " << MaxBoundaryShift(mesh, ref_mesh)
            << std::endl;
    }


    // check: H1 seminorm and L2 norm of u (printed only when kEnableChecks is true)
    void ReportSolutionNorms(mfem::GridFunction& u, const char* label) {
        if (!kEnableChecks) { return; }

        mfem::FiniteElementSpace* fes = u.FESpace();

        // H1 seminorm: sqrt(int |grad u|^2)
        mfem::BilinearForm stiffness(fes);
        stiffness.AddDomainIntegrator(new mfem::DiffusionIntegrator);
        stiffness.Assemble();
        stiffness.Finalize();
        const double h1_semi = std::sqrt(std::max(stiffness.InnerProduct(u, u), 0.0));

        // L2 norm: sqrt(int u^2)
        mfem::BilinearForm mass(fes);
        mass.AddDomainIntegrator(new mfem::MassIntegrator);
        mass.Assemble();
        mass.Finalize();
        const double l2 = std::sqrt(std::max(mass.InnerProduct(u, u), 0.0));

        std::cout << std::setprecision(8)
            << "[check] solution (" << label << "): "
            << "|u|_H1 = " << h1_semi
            << ", ||u||_L2 = " << l2
            << std::endl;
        }
    }


    // elasticity mesh motion: one linear solve, K d = F(monitor)
    bool ComputeNewNodes(mfem::Mesh& mesh, mfem::Mesh& ref_mesh, const mfem::GridFunction& monitor, double force_scale, mfem::Vector& new_nodes, double pLambda, double pMu) {
        // validation
        if (!IsSupportedMesh(mesh) || !IsSupportedMesh(ref_mesh)) { return false; }
        const int nv = mesh.GetNV();
        if (ref_mesh.GetNV() != nv || ref_mesh.GetNE() != mesh.GetNE()) { return false; }
        if (monitor.Size() != nv) { return false; }
        if (ref_mesh.bdr_attributes.Size() == 0) { return false; }
        if (force_scale <= 0.0) { return false; }

        // the monitor is a density, so it must be positive and finite
        const double mmin = monitor.Min();
        const double mmax = monitor.Max();
        if (!std::isfinite(mmin) || !std::isfinite(mmax) || mmin <= 0.0) { return false; }

        // finite element spaces on the reference mesh
        mfem::H1_FECollection fec(1, 2);
        mfem::FiniteElementSpace sfes(&ref_mesh, &fec, 1, mfem::Ordering::byNODES);
        mfem::FiniteElementSpace vfes(&ref_mesh, &fec, 2, mfem::Ordering::byNODES);
        if (sfes.GetNDofs() != nv) { return false; }

        // boundary: all boundary nodes are fixed
        mfem::Array<int> ess_v;
        GetBoundaryDofs(vfes, ess_v);

        // coordinates: xi = reference (stress-free), x0 = current positions
        mfem::Vector xi, x0;
        GetCoordinates(ref_mesh, xi);
        GetCoordinates(mesh, x0);

        // area-weighted constant c = |Omega| / int(1/m), integrated on the reference mesh
        mfem::LinearForm weights(&sfes);
        mfem::ConstantCoefficient one(1.0);
        weights.AddDomainIntegrator(new mfem::DomainLFIntegrator(one));
        weights.Assemble();
        mfem::Vector inv_monitor(nv);
        for (int i = 0; i < nv; i++) { inv_monitor(i) = 1.0 / monitor(i); }
        const double domain_area = weights.Sum();
        const double c = domain_area / (weights * inv_monitor);

        // target area factor s = c/m - 1 (zero mean by the choice of c)
        mfem::GridFunction s(&sfes);
        for (int i = 0; i < nv; i++) { s(i) = c * inv_monitor(i) - 1.0; }

        if (kEnableChecks) std::cout << std::setprecision(6) << "[check] monitor range: " << mmin << " .. " << mmax << ", target area ratio = " << mmax / mmin << std::endl;

        // material parameters
        const double nu = kPoissonRatio;
        double lambda = !std::isnan(pLambda) ? pLambda : kYoung * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        double mu = !std::isnan(pMu) ? pMu : kYoung / (2.0 * (1.0 + nu));
        const double pmod = lambda + 2.0 * mu;

        // elasticity stiffness matrix K
        mfem::ConstantCoefficient lambda_coef(lambda);
        mfem::ConstantCoefficient mu_coef(mu);
        mfem::BilinearForm stiffness(&vfes);
        stiffness.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda_coef, mu_coef));
        stiffness.Assemble();

        // driving force F = -force_scale * (lambda + 2 mu) * grad(s)
        mfem::GradientGridFunctionCoefficient grad_s(&s);
        mfem::LinearForm force(&vfes);
        force.AddDomainIntegrator(new mfem::VectorDomainLFIntegrator(grad_s));
        force.Assemble();
        mfem::Vector b(force);
        b *= -force_scale * pmod;

        // initial displacement (carries the boundary values and the CG initial guess)
        mfem::GridFunction disp(&vfes);
        for (int k = 0; k < 2 * nv; k++) { disp(k) = x0(k) - xi(k); }

        // linear system with boundary conditions eliminated (copy_interior = 1)
        mfem::SparseMatrix A;
        mfem::Vector X, B;
        stiffness.FormLinearSystem(ess_v, disp, b, A, X, B, 1);

        // solve and recover
        if (!SolveSPD(A, B, X)) { return false; }
        stiffness.RecoverFEMSolution(X, b, disp);

        // new positions x = xi + d
        mfem::Vector x(2 * nv);
        for (int k = 0; k < 2 * nv; k++) { x(k) = xi(k) + disp(k); }
        if (!std::isfinite(x.Norml2())) { return false; }

        // mesh validity guard on a copy (always active, the backtracking relies on it)
        mfem::Mesh trial(mesh);
        SetCoordinates(trial, x);
        if (CountInvertedElements(trial) > 0) { return false; }

        // output
        new_nodes = x;
        return true;
    }


    // full adaptive Poisson loop
    bool SolvePoissonAdaptive(mfem::Mesh& mesh, mfem::Coefficient& f, mfem::Coefficient& g, mfem::Coefficient& kappa, int num_cycles, double force_scale, mfem::Vector& u_nodal, double lambda, double mu)
    {
        // validation
        if (!IsSupportedMesh(mesh)) { return false; }
        if (mesh.bdr_attributes.Size() == 0) { return false; }

        // the reference (stress-free) mesh stays fixed for all cycles
        mfem::Mesh ref_mesh(mesh);
        mfem::H1_FECollection fec(1, mesh.Dimension());
        bool fully_adapted = true;

        ReportMeshValidity(mesh, ref_mesh, "initial");

        // adaptation cycles
        for (int cycle = 0; cycle < num_cycles; cycle++) {
            const std::string cycle_name = "cycle " + std::to_string(cycle);

            // Poisson solve on the current mesh
            mfem::FiniteElementSpace fes(&mesh, &fec);
            mfem::GridFunction u(&fes);
            if (!SolvePoisson(mesh, f, g, kappa, u)) { return false; }
            ReportSolutionNorms(u, cycle_name.c_str());

            // monitor from the solution (P1 field on the same mesh)
            mfem::GridFunction monitor(&fes);
            ComputeMonitor(mesh, u, monitor);

            // mesh motion, halving the force if the result is invalid
            mfem::Vector new_nodes;
            bool moved = false;
            double scale = force_scale;
            for (int attempt = 0; attempt < kMaxBacktracks; attempt++) {
                if (ComputeNewNodes(mesh, ref_mesh, monitor, scale, new_nodes, lambda, mu)) {
                    moved = true;
                    break;
                }
                if (kEnableChecks) {
                    std::cout << "[check] " << cycle_name << ": motion failed with force_scale = " << scale << ", halving" << std::endl;
                }
                scale *= 0.5;
            }
            if (!moved) { fully_adapted = false; break; }

            // apply the new node positions
            SetCoordinates(mesh, new_nodes);
            ReportMeshValidity(mesh, ref_mesh, cycle_name.c_str());
        }

        // final Poisson solve on the last valid mesh
        mfem::FiniteElementSpace fes(&mesh, &fec);
        mfem::GridFunction u(&fes);
        if (!SolvePoisson(mesh, f, g, kappa, u)) { return false; }
        ReportSolutionNorms(u, "final");
        u_nodal = u;

        return fully_adapted;
    }

}
