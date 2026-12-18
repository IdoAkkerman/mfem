#include "indicator.hpp"
#include <cmath>

using namespace mfem;

namespace adaptivity {
    
namespace {
    class HessianNormCoefficient : public Coefficient {
    public:
        explicit HessianNormCoefficient(const GridFunction &g) : g_(g) {}
        double Eval(ElementTransformation &T, const IntegrationPoint &ip) override {
            T.SetIntPoint(&ip);
            g_.GetVectorGradient(T, grad_);
            return std::sqrt(grad_.FNorm2());
    }
    private:
        const GridFunction &g_;
        DenseMatrix grad_;
    };
}

void ComputeMonitor(const GridFunction &u, FiniteElementSpace &sfes, double alpha, double power, GridFunction &m) {
    Mesh &mesh = *sfes.GetMesh();
    const int dim = mesh.Dimension();
    double volume = 0.0;
    for (int i = 0; i < mesh.GetNE(); i++) { volume += mesh.GetElementVolume(i); }

    // 1. gradient
    FiniteElementSpace gfes(&mesh, sfes.FEColl(), dim);
    GridFunction g(&gfes);
    GradientGridFunctionCoefficient grad_u(&u);
    g.ProjectDiscCoefficient(grad_u, GridFunction::ARITHMETIC);

    // 2. Hessian norm, averaged to nodes
    HessianNormCoefficient hess(g);
    GridFunction q(&sfes);
    q.ProjectDiscCoefficient(hess, GridFunction::ARITHMETIC);

    GridFunctionCoefficient qc(&q);
    LinearForm w(&sfes);
    w.AddDomainIntegrator(new DomainLFIntegrator(qc));
    w.Assemble();
    const double qmean = w.Sum() / volume;

    // 3. monitor
    for (int i = 0; i < m.Size(); i++) {
        m(i) = (qmean > 0.0) ? std::pow(1.0 + alpha * q(i) / qmean, power) : 1.0;
    }
}

}
