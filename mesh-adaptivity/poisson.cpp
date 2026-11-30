#include "poisson.hpp"

namespace adaptivity
{

// Solves the variable-coefficient Poisson equation using the finite
// element space associated with u. The system is reassembled on each
// call to account for changes in mesh geometry.
bool SolvePoisson(
    mfem::Mesh& mesh,
    mfem::Coefficient& f,
    mfem::Coefficient& g,
    mfem::Coefficient& kappa,
    mfem::GridFunction& u
)
{
    mfem::FiniteElementSpace* fes = u.FESpace();

    if (fes == nullptr ||
        fes->GetMesh() != &mesh ||
        fes->GetVDim() != 1 ||
        u.Size() != fes->GetVSize() ||
        mesh.Dimension() != 2 ||
        mesh.GetNE() == 0 ||
        mesh.bdr_attributes.Size() == 0)
    {
        return false;
    }

    // Identify essential degrees of freedom on external boundaries.
    mfem::Array<int> ess_bdr(mesh.bdr_attributes.Max());
    ess_bdr = 0;

    mesh.MarkExternalBoundaries(ess_bdr);

    mfem::Array<int> ess_tdof_list;
    fes->GetEssentialTrueDofs(ess_bdr, ess_tdof_list);

    if (ess_tdof_list.Size() == 0)
    {
        return false;
    }

    u = 0.0;
    u.ProjectBdrCoefficient(g, ess_bdr);

    // Use higher-order quadrature for nonpolynomial coefficients when
    // the mesh has a uniform element geometry.
    const auto geometry = mesh.GetElementBaseGeometry(0);
    bool uniform_geometry = true;

    for (int e = 1; e < mesh.GetNE(); ++e)
    {
        if (mesh.GetElementBaseGeometry(e) != geometry)
        {
            uniform_geometry = false;
            break;
        }
    }

    const mfem::IntegrationRule* integration_rule = nullptr;

    if (uniform_geometry)
    {
        const int quadrature_order =
            2 * fes->GetMaxElementOrder() + 4;

        integration_rule = &mfem::IntRules.Get(
            geometry,
            quadrature_order
        );
    }

    // Assemble the right-hand side: integral(f * v) dOmega.
    mfem::LinearForm b(fes);

    auto* rhs_integrator = new mfem::DomainLFIntegrator(f);

    if (integration_rule != nullptr)
    {
        rhs_integrator->SetIntRule(integration_rule);
    }

    b.AddDomainIntegrator(rhs_integrator);
    b.Assemble();

    // Assemble the stiffness matrix:
    // integral(kappa * grad(u) . grad(v)) dOmega.
    mfem::BilinearForm a(fes);

    auto* diffusion_integrator =
        new mfem::DiffusionIntegrator(kappa);

    if (integration_rule != nullptr)
    {
        diffusion_integrator->SetIntRule(integration_rule);
    }

    a.AddDomainIntegrator(diffusion_integrator);
    a.Assemble();

    // Construct the linear system with prescribed Dirichlet values.
    mfem::SparseMatrix A;
    mfem::Vector X;
    mfem::Vector B;

    a.FormLinearSystem(
        ess_tdof_list,
        u,
        b,
        A,
        X,
        B
    );

    // Solve using Gauss-Seidel preconditioned conjugate gradients.
    mfem::GSSmoother preconditioner(A);

    mfem::CGSolver solver;

    solver.SetRelTol(1e-12);
    solver.SetAbsTol(0.0);
    solver.SetMaxIter(100000);
    solver.SetPrintLevel(0);

    solver.SetPreconditioner(preconditioner);
    solver.SetOperator(A);

    solver.Mult(B, X);

    if (!solver.GetConverged())
    {
        return false;
    }

    // Recover the finite element solution, including boundary values.
    a.RecoverFEMSolution(X, b, u);

    return true;
}

}