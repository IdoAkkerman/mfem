#include "poisson.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <utility>

namespace swirl_diffusion
{

constexpr mfem::real_t pi = 3.14159265358979323846;

// Manufactured problem on the unit square:
//
//     -div(kappa * grad(u)) = f
//
//     u_exact = x(1-x)y(1-y) * exp(-q)
//     kappa   = exp(q)
//
// where q is an anisotropic Gaussian with spatially varying rotation.
// The Dirichlet boundary condition is u = 0.

// Evaluates the Gaussian exponent q, its gradient and Laplacian.
// Inputs: spatial coordinates and Gaussian parameters.
// Output: q, qx, qy and Laplacian(q).
class SwirlExponent
{
public:
    struct Value
    {
        mfem::real_t q;
        mfem::real_t qx;
        mfem::real_t qy;
        mfem::real_t lap;
    };

    SwirlExponent(
        mfem::real_t alpha_,
        mfem::real_t beta_,
        mfem::real_t omega_,
        mfem::real_t x0_,
        mfem::real_t y0_
    )
        : alpha(alpha_),
          beta(beta_),
          omega(omega_),
          x0(x0_),
          y0(y0_)
    {
    }

    Value Eval(mfem::real_t x, mfem::real_t y) const
    {
        const mfem::real_t X = x - x0;
        const mfem::real_t Y = y - y0;

        const mfem::real_t r2 = X * X + Y * Y;
        const mfem::real_t theta = omega * r2;

        const mfem::real_t cs = std::cos(theta);
        const mfem::real_t sn = std::sin(theta);

        const mfem::real_t xi = cs * X + sn * Y;
        const mfem::real_t eta = -sn * X + cs * Y;

        const mfem::real_t diff = alpha - beta;
        const mfem::real_t swirl =
            4.0 * omega * diff * xi * eta;

        return {
            alpha * xi * xi + beta * eta * eta,

            2.0 * (alpha * xi * cs - beta * eta * sn)
            + swirl * X,

            2.0 * (alpha * xi * sn + beta * eta * cs)
            + swirl * Y,

            2.0 * (alpha + beta)
            + 6.0 * swirl
            + 8.0 * omega * omega * r2 * diff
              * (eta * eta - xi * xi)
        };
    }

private:
    mfem::real_t alpha;
    mfem::real_t beta;
    mfem::real_t omega;
    mfem::real_t x0;
    mfem::real_t y0;
};

// Diffusion coefficient kappa = exp(q).
// Inputs: spatial coordinates and Gaussian exponent.
// Output: diffusion coefficient value.
mfem::real_t DiffusionCoefficient(
    const mfem::Vector& x,
    const SwirlExponent& exponent
)
{
    return std::exp(exponent.Eval(x(0), x(1)).q);
}

// Manufactured source term derived from -div(kappa * grad(u)) = f.
// Inputs: spatial coordinates and Gaussian exponent.
// Output: source term value.
mfem::real_t SourceTerm(
    const mfem::Vector& x,
    const SwirlExponent& exponent
)
{
    const mfem::real_t x_coord = x(0);
    const mfem::real_t y_coord = x(1);

    const SwirlExponent::Value e =
        exponent.Eval(x_coord, y_coord);

    const mfem::real_t g =
        x_coord * (1.0 - x_coord)
        * y_coord * (1.0 - y_coord);

    const mfem::real_t gx =
        (1.0 - 2.0 * x_coord)
        * y_coord * (1.0 - y_coord);

    const mfem::real_t gy =
        x_coord * (1.0 - x_coord)
        * (1.0 - 2.0 * y_coord);

    const mfem::real_t minus_lap_g =
        2.0 * x_coord * (1.0 - x_coord)
        + 2.0 * y_coord * (1.0 - y_coord);

    return minus_lap_g
           + gx * e.qx
           + gy * e.qy
           + g * e.lap;
}

// Homogeneous Dirichlet boundary condition.
// Input: boundary coordinates.
// Output: boundary value zero.
mfem::real_t BoundaryValue(const mfem::Vector& x)
{
    (void)x;
    return 0.0;
}

// Manufactured solution u = x(1-x)y(1-y) * exp(-q).
// Inputs: spatial coordinates and Gaussian exponent.
// Output: exact solution value.
mfem::real_t ExactSolution(
    const mfem::Vector& x,
    const SwirlExponent& exponent
)
{
    const mfem::real_t x_coord = x(0);
    const mfem::real_t y_coord = x(1);

    const mfem::real_t g =
        x_coord * (1.0 - x_coord)
        * y_coord * (1.0 - y_coord);

    return g * std::exp(-exponent.Eval(x_coord, y_coord).q);
}

// Analytical gradient of the manufactured solution.
// Inputs: spatial coordinates and Gaussian exponent.
// Output: gradient of the exact solution.
void ExactGradient(
    const mfem::Vector& x,
    mfem::Vector& gradient,
    const SwirlExponent& exponent
)
{
    const mfem::real_t x_coord = x(0);
    const mfem::real_t y_coord = x(1);

    const SwirlExponent::Value e =
        exponent.Eval(x_coord, y_coord);

    const mfem::real_t g =
        x_coord * (1.0 - x_coord)
        * y_coord * (1.0 - y_coord);

    const mfem::real_t exp_mq = std::exp(-e.q);

    gradient.SetSize(2);

    gradient(0) = exp_mq * (
        (1.0 - 2.0 * x_coord)
        * y_coord * (1.0 - y_coord)
        - g * e.qx
    );

    gradient(1) = exp_mq * (
        x_coord * (1.0 - x_coord)
        * (1.0 - 2.0 * y_coord)
        - g * e.qy
    );
}

// Computes L2 and H1 seminorm errors using higher-order quadrature.
// Inputs: numerical solution, exact coefficients and NURBS order.
// Output: pair containing the L2 and H1 seminorm errors.
std::pair<double, double> ComputeError(
    const mfem::GridFunction& u,
    mfem::Coefficient& exact_solution,
    mfem::VectorCoefficient& exact_gradient,
    int order
)
{
    const mfem::IntegrationRule*
        error_irs[mfem::Geometry::NumGeom] = {};

    const int quadrature_order = 2 * order + 8;

    error_irs[mfem::Geometry::SQUARE] =
        &mfem::IntRules.Get(
            mfem::Geometry::SQUARE,
            quadrature_order
        );

    const double l2_error =
        u.ComputeL2Error(exact_solution, error_irs);

    const double h1_error =
        u.ComputeGradError(&exact_gradient, error_irs);

    return {l2_error, h1_error};
}

}

// Tests the variable-coefficient Poisson solver using a swirling
// manufactured solution and NURBS discretization.
// Returns 0 if the solves succeed and errors decrease under refinement.
int main(int argc, char* argv[])
{
    const char* mesh_file = "../mfem/data/square-nurbs.mesh";

    int order = 2;
    int ref_levels = 4;

    mfem::real_t alpha = 100.0;
    mfem::real_t beta = 1.0;
    mfem::real_t omega = 1.5 * swirl_diffusion::pi;
    mfem::real_t x0 = 0.5;
    mfem::real_t y0 = 0.5;

    mfem::OptionsParser args(argc, argv);

    args.AddOption(
        &mesh_file, "-m", "--mesh",
        "NURBS mesh file."
    );

    args.AddOption(
        &order, "-o", "--order",
        "Polynomial order of the NURBS space."
    );

    args.AddOption(
        &ref_levels, "-r", "--refine",
        "Maximum number of uniform refinements."
    );

    args.AddOption(
        &alpha, "-a", "--alpha",
        "Gaussian parameter alpha."
    );

    args.AddOption(
        &beta, "-b", "--beta",
        "Gaussian parameter beta."
    );

    args.AddOption(
        &omega, "-w", "--omega",
        "Swirl strength."
    );

    args.AddOption(
        &x0, "-x0", "--x0",
        "Gaussian centre, x coordinate."
    );

    args.AddOption(
        &y0, "-y0", "--y0",
        "Gaussian centre, y coordinate."
    );

    args.ParseCheck();

    if (order < 1 || ref_levels < 2)
    {
        std::cerr << "ERROR: Order must be at least 1 and "
                  << "refinement levels at least 2.\n";
        return 1;
    }

    std::ifstream mesh_check(mesh_file);

    if (!mesh_check)
    {
        std::cerr << "ERROR: Cannot open mesh file: "
                  << mesh_file << "\n";
        return 1;
    }

    const swirl_diffusion::SwirlExponent exponent(
        alpha,
        beta,
        omega,
        x0,
        y0
    );

    mfem::FunctionCoefficient f(
        [&](const mfem::Vector& x)
        {
            return swirl_diffusion::SourceTerm(x, exponent);
        }
    );

    mfem::FunctionCoefficient g(swirl_diffusion::BoundaryValue);

    mfem::FunctionCoefficient kappa(
        [&](const mfem::Vector& x)
        {
            return swirl_diffusion::DiffusionCoefficient(x, exponent);
        }
    );

    mfem::FunctionCoefficient exact_solution(
        [&](const mfem::Vector& x)
        {
            return swirl_diffusion::ExactSolution(x, exponent);
        }
    );

    mfem::VectorFunctionCoefficient exact_gradient(
        2,
        [&](const mfem::Vector& x, mfem::Vector& gradient)
        {
            swirl_diffusion::ExactGradient(x, gradient, exponent);
        }
    );

    double previous_l2 = -1.0;
    double previous_h1 = -1.0;
    double previous_h = -1.0;

    double first_l2 = -1.0;
    double first_h1 = -1.0;

    double final_l2 = -1.0;
    double final_h1 = -1.0;

    std::cout << "\nSwirl Diffusion NURBS Convergence Test\n";
    std::cout << "========================================\n";

    std::cout << std::scientific << std::setprecision(6);

    std::cout << "NURBS order: " << order << "\n";
    std::cout << "Alpha: " << alpha << "\n";
    std::cout << "Beta: " << beta << "\n";
    std::cout << "Omega: " << omega << "\n";

    for (int r = 1; r <= ref_levels; ++r)
    {
        mfem::Mesh mesh(mesh_file, 1, 1);

        // Refine the mesh before elevating the NURBS polynomial order.
        for (int l = 0; l < r; ++l)
        {
            mesh.UniformRefinement();
        }

        if (!mesh.IsNURBS())
        {
            std::cerr << "ERROR: The supplied mesh is not a NURBS mesh.\n";
            return 1;
        }

        mfem::NURBSFECollection fec(order);

        mfem::FiniteElementSpace fes(
            &mesh,
            new mfem::NURBSExtension(mesh.NURBSExt(), order),
            &fec
        );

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
            std::cerr << "ERROR: Solver failed for refinement level "
                      << r << "\n";
            return 1;
        }

        const auto errors = swirl_diffusion::ComputeError(
            u,
            exact_solution,
            exact_gradient,
            order
        );

        const double l2_error = errors.first;
        const double h1_error = errors.second;

        if (!std::isfinite(l2_error) ||
            !std::isfinite(h1_error) ||
            l2_error <= 0.0 ||
            h1_error <= 0.0)
        {
            std::cerr << "ERROR: Invalid error values for refinement level "
                      << r << "\n";
            return 1;
        }

        const double h =
            1.0 / std::sqrt(static_cast<double>(mesh.GetNE()));

        std::cout << "\nRefinement level: " << r;
        std::cout << "\nNumber of elements: " << mesh.GetNE();
        std::cout << "\nDegrees of freedom: "
                  << fes.GetTrueVSize();

        std::cout << "\nCharacteristic mesh size h: " << h;
        std::cout << "\nL2 error: " << l2_error;
        std::cout << "\nH1 seminorm error: " << h1_error;

        if (previous_l2 > 0.0 &&
            previous_h1 > 0.0 &&
            previous_h > h)
        {
            const double l2_rate =
                std::log(previous_l2 / l2_error)
                / std::log(previous_h / h);

            const double h1_rate =
                std::log(previous_h1 / h1_error)
                / std::log(previous_h / h);

            std::cout << "\nL2 convergence rate: "
                      << l2_rate;

            std::cout << "\nH1 convergence rate: "
                      << h1_rate;
        }

        std::cout << "\n----------------------------------------\n";

        if (r == 1)
        {
            first_l2 = l2_error;
            first_h1 = h1_error;
        }

        final_l2 = l2_error;
        final_h1 = h1_error;

        previous_l2 = l2_error;
        previous_h1 = h1_error;
        previous_h = h;
    }

    if (final_l2 < first_l2 && final_h1 < first_h1)
    {
        std::cout << "\nPASS: Errors decrease under mesh refinement.\n";
        return 0;
    }

    std::cerr << "\nFAIL: Errors did not decrease under mesh refinement.\n";
    return 1;
}