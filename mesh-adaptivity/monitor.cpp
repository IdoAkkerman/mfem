#include "monitor.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace adaptivity {
namespace {

using namespace mfem;

constexpr double roundoff = 64.0 * std::numeric_limits<real_t>::epsilon();
constexpr int error_quadrature_order = 10;

bool IsP1(const FiniteElementSpace* space, const Mesh& mesh, int vdim)
{
    return space && space->GetMesh() == &mesh && space->GetVDim() == vdim
           && dynamic_cast<const H1_FECollection*>(space->FEColl())
           && space->GetMaxElementOrder() == 1 && space->GetNDofs() == mesh.GetNV();
}

bool AtRoundoff(double maximum, double scale)
{
    if (!std::isfinite(scale)) {
        throw std::domain_error("nonfinite indicator scale in monitor");
    }
    return maximum <= roundoff * scale;
}

Vector ElementAreas(Mesh& mesh)
{
    Vector areas(mesh.GetNE());
    for (int e = 0; e < mesh.GetNE(); ++e) {
        if (mesh.GetElementBaseGeometry(e) != Geometry::TRIANGLE) {
            throw std::invalid_argument("monitor requires triangular elements");
        }
        areas(e) = mesh.GetElementVolume(e);
        if (!std::isfinite(areas(e)) || areas(e) <= 0.0) {
            throw std::invalid_argument("monitor requires positive finite element areas");
        }
    }
    return areas;
}

// Columns are cells or vertices; rows are field components.
void AverageAtVertices(const Vector& areas, const DenseMatrix& cell_values,
                       GridFunction& field)
{
    auto* space = field.FESpace();
    const Mesh& mesh = *space->GetMesh();
    DenseMatrix values(cell_values.Height(), mesh.GetNV());
    Vector patch_area(mesh.GetNV());
    values = 0.0;
    patch_area = 0.0;
    Array<int> vertices;
    for (int e = 0; e < mesh.GetNE(); ++e) {
        mesh.GetElementVertices(e, vertices);
        for (int v : vertices) {
            for (int d = 0; d < values.Height(); ++d) {
                values(d, v) += areas(e) * cell_values(d, e);
            }
            patch_area(v) += areas(e);
        }
    }
    Array<int> dofs;
    for (int v = 0; v < mesh.GetNV(); ++v) {
        if (!std::isfinite(patch_area(v)) || patch_area(v) <= 0.0) {
            throw std::invalid_argument("monitor requires positive finite vertex patch areas");
        }
        space->GetVertexDofs(v, dofs);
        for (int d = 0; d < values.Height(); ++d) {
            const double value = values(d, v) / patch_area(v);
            if (!std::isfinite(value)) {
                throw std::domain_error("nonfinite vertex average in monitor");
            }
            field(space->DofToVDof(dofs[0], d)) = value;
        }
    }
}

double ElementRms(double squared_integral, double area)
{
    const double mean_square = squared_integral / area;
    if (!std::isfinite(mean_square) || mean_square < 0.0) {
        throw std::domain_error("invalid squared error integral in monitor");
    }
    return std::sqrt(mean_square);
}

void NormalizeError(Vector& errors, double scale, double alpha)
{
    const double maximum = errors.Max();
    if (AtRoundoff(maximum, scale)) {
        errors = 1.0;
        return;
    }
    // Adapt the scalar error-to-monitor map from Lang et al. (2003), Eq. (4.6).
    const double strength = std::sqrt(alpha);
    for (int e = 0; e < errors.Size(); ++e) {
        errors(e) = std::hypot(1.0, strength * (errors(e) / maximum));
    }
}

void ExactErrorMonitor(Mesh& mesh, const GridFunction& u, Coefficient& exact,
                       const Vector& areas, double alpha, Vector& values)
{
    const IntegrationRule& rule = IntRules.Get(Geometry::TRIANGLE, error_quadrature_order);
    double scale = u.Normlinf();
    for (int e = 0; e < mesh.GetNE(); ++e) {
        auto* T = mesh.GetElementTransformation(e);
        double integral = 0.0;
        for (int q = 0; q < rule.GetNPoints(); ++q) {
            const auto& ip = rule.IntPoint(q);
            T->SetIntPoint(&ip);
            const double true_value = exact.Eval(*T, ip);
            const double error = true_value - u.GetValue(*T, ip);
            scale = std::max(scale, std::abs(true_value));
            integral += ip.weight * T->Weight() * error * error;
        }
        values(e) = ElementRms(integral, areas(e));
    }
    // The scale of the subtraction sets the floor for a resolvable error.
    NormalizeError(values, scale, alpha);
}

void ReadGradients(Mesh& mesh, const GridFunction& u, DenseMatrix& gradients)
{
    const auto& center = Geometries.GetCenter(Geometry::TRIANGLE);
    Vector gradient;
    for (int e = 0; e < mesh.GetNE(); ++e) {
        auto* T = mesh.GetElementTransformation(e);
        T->SetIntPoint(&center);
        gradients.GetColumnReference(e, gradient);
        u.GetGradient(*T, gradient);
    }
}

void HessianMonitor(Mesh& mesh, const GridFunction& recovered, const Vector& areas,
                    double roundoff_scale, double alpha, Vector& values)
{
    // Isotropic L2 interpolation density in 2D (Huang, 2006, Eqs. (3.22)-(3.24)).
    constexpr double exponent = 2.0 / 3.0;
    const auto& center = Geometries.GetCenter(Geometry::TRIANGLE);
    DenseMatrix derivative;
    for (int e = 0; e < mesh.GetNE(); ++e) {
        auto* T = mesh.GetElementTransformation(e);
        T->SetIntPoint(&center);
        recovered.GetVectorGradient(*T, derivative);
        const double mixed = 0.5 * (derivative(0, 1) + derivative(1, 0));
        values(e) = std::hypot(derivative(0, 0), derivative(1, 1), std::sqrt(2.0) * mixed);
        if (!std::isfinite(values(e))) {
            throw std::domain_error("nonfinite recovered Hessian");
        }
    }
    const double maximum = values.Max();
    if (AtRoundoff(maximum, roundoff_scale)) {
        values = 1.0;
        return;
    }

    // Work in units of the largest Hessian norm when computing S_H.
    double weighted_sum = 0.0, total_area = 0.0;
    for (int e = 0; e < mesh.GetNE(); ++e) {
        values(e) /= maximum;
        weighted_sum += areas(e) * std::pow(values(e), exponent);
        total_area += areas(e);
    }
    const double scaled_curvature = std::pow(weighted_sum / total_area, 1.5);
    for (int e = 0; e < mesh.GetNE(); ++e) {
        values(e) = std::pow(1.0 + alpha * (values(e) / scaled_curvature), exponent);
    }
}

void ZZMonitor(Mesh& mesh, const GridFunction& recovered, DenseMatrix& gradients,
               const Vector& areas, double gradient_scale, double alpha, Vector& values)
{
    // Gradient recovery discrepancy in the spirit of Zienkiewicz and Zhu (1987).
    const IntegrationRule& rule = IntRules.Get(Geometry::TRIANGLE, error_quadrature_order);
    Vector gradient, diff;
    for (int e = 0; e < mesh.GetNE(); ++e) {
        auto* T = mesh.GetElementTransformation(e);
        gradients.GetColumnReference(e, gradient);
        double integral = 0.0;
        for (int q = 0; q < rule.GetNPoints(); ++q) {
            const auto& ip = rule.IntPoint(q);
            T->SetIntPoint(&ip);
            recovered.GetVectorValue(*T, ip, diff);
            diff -= gradient;
            integral += ip.weight * T->Weight() * (diff * diff);
        }
        values(e) = ElementRms(integral, areas(e));
    }
    NormalizeError(values, gradient_scale, alpha);
}

void RecoveryMonitor(Mesh& mesh, const GridFunction& u, const Vector& areas,
                     const MonitorOptions& options, Vector& values)
{
    DenseMatrix gradients(2, mesh.GetNE());
    ReadGradients(mesh, u, gradients);
    FiniteElementSpace space(&mesh, u.FESpace()->FEColl(), 2, Ordering::byNODES);
    GridFunction recovered(&space);
    AverageAtVertices(areas, gradients, recovered);

    // Each differentiation can magnify nodal roundoff by a factor of order ||J^-1||.
    const auto& center = Geometries.GetCenter(Geometry::TRIANGLE);
    double inverse_length = 0.0;
    for (int e = 0; e < mesh.GetNE(); ++e) {
        auto* T = mesh.GetElementTransformation(e);
        T->SetIntPoint(&center);
        inverse_length = std::max(inverse_length, T->InverseJacobian().FNorm());
    }
    const double gradient_scale = u.Normlinf() * inverse_length;
    if (options.type == MonitorType::RecoveredHessian) {
        HessianMonitor(mesh, recovered, areas, gradient_scale * inverse_length,
                       options.alpha, values);
    } else {
        ZZMonitor(mesh, recovered, gradients, areas, gradient_scale, options.alpha, values);
    }
}

} // namespace

void ComputeMonitor(Mesh& mesh, const GridFunction& u, GridFunction& monitor,
                    const MonitorOptions& options, Coefficient* exact_solution)
{
    if (!std::isfinite(options.alpha) || options.alpha < 0.0) {
        throw std::invalid_argument("monitor strength must be finite and nonnegative");
    }
    const bool uses_exact = options.type == MonitorType::ExactError;
    const bool uses_recovery = options.type == MonitorType::RecoveredHessian
                               || options.type == MonitorType::ZZ;
    if (!uses_exact && !uses_recovery && options.type != MonitorType::Gradient) {
        throw std::invalid_argument("unknown monitor type");
    }
    if (uses_exact && !exact_solution) {
        throw std::invalid_argument("exact error monitor requires an exact solution");
    }
    const auto* geometry = mesh.GetNodalFESpace();
    if (mesh.Dimension() != 2 || mesh.SpaceDimension() != 2 || mesh.GetNE() == 0
        || mesh.Nonconforming() || (geometry && !IsP1(geometry, mesh, 2))
        || !IsP1(u.FESpace(), mesh, 1) || !IsP1(monitor.FESpace(), mesh, 1)
        || u.Size() != mesh.GetNV() || monitor.Size() != mesh.GetNV()
        || u.HostRead() == monitor.HostRead()) {
        throw std::invalid_argument("monitor requires distinct scalar P1 fields on one planar affine mesh");
    }
    const Vector areas = ElementAreas(mesh);
    if (options.alpha == 0.0) {
        monitor = 1.0;
        return;
    }

    DenseMatrix cell_values(1, mesh.GetNE());
    Vector values(cell_values.Data(), mesh.GetNE());
    if (uses_exact) {
        ExactErrorMonitor(mesh, u, *exact_solution, areas, options.alpha, values);
    } else if (uses_recovery) {
        RecoveryMonitor(mesh, u, areas, options, values);
    } else {
        // Physical-gradient arc-length monitor (Budd et al., 2009, Eq. (2.19)).
        DenseMatrix gradients(2, mesh.GetNE());
        ReadGradients(mesh, u, gradients);
        const double strength = std::sqrt(options.alpha);
        Vector gradient;
        for (int e = 0; e < mesh.GetNE(); ++e) {
            gradients.GetColumnReference(e, gradient);
            values(e) = std::hypot(1.0, strength * gradient.Norml2());
        }
    }

    AverageAtVertices(areas, cell_values, monitor);
    if (monitor.Min() <= 0.0) {
        throw std::domain_error("monitor value must be positive");
    }
}

} // namespace adaptivity
