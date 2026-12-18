
#include "mover.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

using namespace mfem;

namespace adaptivity {

ElasticityMover::ElasticityMover(Mesh &mesh, double lambda, double mu)
    : mesh_(mesh),
      ref_(mesh),
      lambda_(lambda),
      mu_(mu),
      vfes_(ref_.GetNodes()->FESpace()),
      sfes_(&ref_, vfes_->FEColl()),
      d_(vfes_),
      a_ref_(&sfes_) {
    d_ = 0.0;
    x_ref_ = *ref_.GetNodes();
    x_target_ = x_ref_;
    BuildBoundaryConstraints();

    L2_FECollection p0fec(0, ref_.Dimension());
    FiniteElementSpace p0fes(&ref_, &p0fec);
    GridFunction area(&p0fes);

    for (int i = 0; i < ref_.GetNE(); i++) {
        area(i) = ref_.GetElementVolume(i);
        volume_ += area(i);
    }

    GridFunctionCoefficient area_c(&area);
    a_ref_.ProjectDiscCoefficient(area_c, GridFunction::ARITHMETIC);
}

void ElasticityMover::BuildBoundaryConstraints() {
    const int dim = ref_.Dimension();
    const double tol = 1e-8;

    std::set<int> fixed;
    Vector n(dim);
    Array<int> sdofs;

    for (int b = 0; b < ref_.GetNBE(); b++) {
        ElementTransformation *T = ref_.GetBdrElementTransformation(b);
        const IntegrationRule &ir = IntRules.Get(T->GetGeometryType(), 4);

        int axis = -1;

        for (int q = 0; q < ir.GetNPoints(); q++) {
            T->SetIntPoint(&ir.IntPoint(q));
            CalcOrtho(T->Jacobian(), n);
            n /= n.Norml2();

            int a = -1;

            for (int c = 0; c < dim; c++) {
                if (std::abs(n(c)) > 1.0 - tol) {
                    a = c;
                }
            }

            axis = (q == 0) ? a : (a == axis ? axis : -1);
        }

        // Fix only the normal component so that nodes can slide along the face or fix all for corners.
        sfes_.GetBdrElementDofs(b, sdofs);

        for (int k = 0; k < sdofs.Size(); k++) {
            const int sd = sdofs[k] >= 0 ? sdofs[k] : -1 - sdofs[k];

            if (axis >= 0) {
                fixed.insert(vfes_->DofToVDof(sd, axis));
            }
            else {
                for (int c = 0; c < dim; c++) {
                    fixed.insert(vfes_->DofToVDof(sd, c));
                }
            }
        }
    }

    ess_.SetSize(0);

    for (int v : fixed) {
        ess_.Append(v);
    }
}

double ElasticityMover::ComputeTarget(const Vector &monitor) {
    MFEM_VERIFY(
        monitor.Size() == sfes_.GetVSize(),
        "monitor has the wrong size"
    );

    const int dim = ref_.Dimension();

    GridFunction s(&sfes_);

    for (int i = 0; i < s.Size(); i++) {
        s(i) = 1.0 / (monitor(i) * a_ref_(i));
    }

    GridFunctionCoefficient sc(&s);
    LinearForm w(&sfes_);

    w.AddDomainIntegrator(new DomainLFIntegrator(sc));
    w.Assemble();

    s *= volume_ / w.Sum();
    s -= 1.0;

    ConstantCoefficient lam(lambda_), mu(mu_);
    GradientGridFunctionCoefficient grad_s(&s);

    ScalarVectorProductCoefficient force(
        -(lambda_ + 2.0 * mu_ / dim),
        grad_s
    );

    LinearForm b(vfes_);
    b.AddDomainIntegrator(new VectorDomainLFIntegrator(force));
    b.Assemble();

    BilinearForm K(vfes_);
    K.AddDomainIntegrator(new ElasticityIntegrator(lam, mu));
    K.Assemble();

    d_ = 0.0;

    OperatorPtr A;
    Vector B, X;

    K.FormLinearSystem(ess_, d_, b, A, X, B);

    GSSmoother M(*A.As<SparseMatrix>());
    PCG(*A, M, B, X, 0, 5000, 1e-12, 0.0);

    K.RecoverFEMSolution(X, b, d_);

    x_target_ = x_ref_;
    x_target_ += d_;

    Vector diff(x_target_);
    diff -= *mesh_.GetNodes();

    return diff.Normlinf();
}

double ElasticityMover::MinDetRatio() {
    double r = std::numeric_limits<double>::infinity();

    for (int i = 0; i < mesh_.GetNE(); i++) {
        const int geom = mesh_.GetElementBaseGeometry(i);

        ElementTransformation *T = mesh_.GetElementTransformation(i);
        ElementTransformation *R = ref_.GetElementTransformation(i);

        auto sample = [&](const IntegrationPoint &ip) {
            T->SetIntPoint(&ip);
            R->SetIntPoint(&ip);

            r = std::min(r, T->Weight() / R->Weight());
        };

        const IntegrationRule &ir = IntRules.Get(
            geom,
            2 * vfes_->GetFE(i)->GetOrder()
        );

        for (int q = 0; q < ir.GetNPoints(); q++) {
            sample(ir.IntPoint(q));
        }

        const IntegrationRule *corners = Geometries.GetVertices(geom);

        for (int v = 0; v < corners->GetNPoints(); v++) {
            sample(corners->IntPoint(v));
        }
    }

    return r;
}

double ElasticityMover::Apply(double omega0, double min_det_ratio, int max_backtracks) {
    GridFunction &X = *mesh_.GetNodes();

    const Vector x_old(X);
    Vector dx(x_target_);
    dx -= x_old;

    double omega = omega0;

    for (int k = 0; k <= max_backtracks; k++, omega *= 0.5) {
        X = x_old;
        X.Add(omega, dx);
        mesh_.NodesUpdated();

        if (MinDetRatio() >= min_det_ratio) {
            return omega;
        }
    }

    X = x_old;
    mesh_.NodesUpdated();

    return 0.0;
}

}
