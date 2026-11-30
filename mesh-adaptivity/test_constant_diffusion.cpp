#include "poisson.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <utility>

namespace constant_diffusion
{

constexpr mfem::real_t pi = 3.14159265358979323846;

// Manufactured solution: u(x,y) = sin(pi*x)sin(pi*y) + x + y.
// Input: spatial coordinates x.
// Output: exact solution value.
mfem::real_t ExactSolution(const mfem::Vector& x)
{
    const mfem::real_t x_coord = x(0);
    const mfem::real_t y_coord = x(1);

    return std::sin(pi * x_coord) * std::sin(pi * y_coord)
           + x_coord + y_coord;
}

// Source term derived from -Delta u = f with kappa = 1.
// Input: spatial coordinates x.
// Output: source term value.
mfem::real_t SourceTerm(const mfem::Vector& x)
{
    const mfem::real_t x_coord = x(0);
    const mfem::real_t y_coord = x(1);

    return 2.0 * pi * pi
           * std::sin(pi * x_coord)
           * std::sin(pi * y_coord);
}

// Dirichlet boundary condition u = g.
// Input: boundary coordinates x.
// Output: exact boundary value.
mfem::real_t BoundaryValue(const mfem::Vector& x)
{
    return ExactSolution(x);
}

// Analytical gradient of the manufactured solution.
// Input: spatial coordinates x.
// Output: gradient of the exact solution.
void ExactGradient(
    const mfem::Vector& x,
    mfem::Vector& gradient
)
{
    const mfem::real_t x_coord = x(0);
    const mfem::real_t y_coord = x(1);

    gradient.SetSize(2);

    gradient(0) =
        pi * std::cos(pi * x_coord) * std::sin(pi * y_coord) + 1.0;

    gradient(1) =
        pi * std::sin(pi * x_coord) * std::cos(pi * y_coord) + 1.0;
}

// Computes the L2 error and H1 seminorm error.
// Inputs: numerical solution and exact solution coefficients.
// Output: pair containing the L2 and H1 seminorm errors.
std::pair<double, double> ComputeError(
    const mfem::GridFunction& u,
    mfem::Coefficient& exact_solution,
    mfem::VectorCoefficient& exact_gradient
)
{
    const double l2_error = u.ComputeL2Error(exact_solution);

    const double h1_error = u.ComputeGradError(&exact_gradient);

    return {l2_error, h1_error};
}

}

// Tests convergence of the Poisson solver on progressively refined
// triangular meshes using first-order H1 finite elements.
// Returns 0 if the expected convergence rates are achieved.
int main()
{
    mfem::FunctionCoefficient f(constant_diffusion::SourceTerm);
    mfem::FunctionCoefficient g(constant_diffusion::BoundaryValue);
    mfem::ConstantCoefficient kappa(1.0);

    mfem::FunctionCoefficient exact_solution(constant_diffusion::ExactSolution);

    mfem::VectorFunctionCoefficient exact_gradient(
        2,
        constant_diffusion::ExactGradient
    );

    const int resolutions[] = {4, 8, 16, 32};

    double previous_l2 = -1.0;
    double previous_h1 = -1.0;

    bool all_tests_passed = true;

    std::cout << "\nConstant-Diffusion Poisson Convergence Test\n";
    std::cout << "========================================\n";

    std::cout << std::scientific << std::setprecision(6);

    for (int n : resolutions)
    {
        mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
            n,
            n,
            mfem::Element::TRIANGLE
        );

        mfem::H1_FECollection fec(1, 2);
        mfem::FiniteElementSpace fes(&mesh, &fec);
        mfem::GridFunction u(&fes);

        const bool success = adaptivity::SolvePoisson(
            mesh,
            f,
            g,
            kappa,
            u
        );

        if (!success)
        {
            std::cerr << "ERROR: Solver failed for n = "
                      << n << "\n";

            return 1;
        }

        const auto errors = constant_diffusion::ComputeError(
            u,
            exact_solution,
            exact_gradient
        );

        const double l2_error = errors.first;
        const double h1_error = errors.second;

        if (!std::isfinite(l2_error) ||
            !std::isfinite(h1_error) ||
            l2_error <= 0.0 ||
            h1_error <= 0.0)
        {
            std::cerr << "ERROR: Invalid error values for n = "
                      << n << "\n";

            return 1;
        }

        std::cout << "\nMesh resolution: " << n << " x " << n;
        std::cout << "\nDegrees of freedom: "
                  << fes.GetTrueVSize();

        std::cout << "\nL2 error: " << l2_error;
        std::cout << "\nH1 seminorm error: " << h1_error;

        if (previous_l2 > 0.0 && previous_h1 > 0.0)
        {
            const double l2_rate =
                std::log(previous_l2 / l2_error)
                / std::log(2.0);

            const double h1_rate =
                std::log(previous_h1 / h1_error)
                / std::log(2.0);

            std::cout << "\nL2 convergence rate: "
                      << l2_rate;

            std::cout << "\nH1 convergence rate: "
                      << h1_rate;

            // Expected P1 convergence rates: L2 = 2, H1 = 1.
            if (l2_rate < 1.5 || h1_rate < 0.8)
            {
                all_tests_passed = false;
            }
        }

        std::cout << "\n----------------------------------------\n";

        previous_l2 = l2_error;
        previous_h1 = h1_error;
    }

    if (all_tests_passed)
    {
        std::cout << "\nPASS: Convergence rates are acceptable.\n";
        return 0;
    }

    std::cerr << "\nFAIL: Convergence rates are below expectations.\n";

    return 1;
}