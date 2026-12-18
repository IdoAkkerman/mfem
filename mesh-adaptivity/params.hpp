#include <iosfwd>
#include <limits>
#include <string>

namespace adaptivity {
    struct Params {
    // Problem
    std::string mesh           = "../data/l-shape.mesh";
    int         refinements    = 3;
    int         solution_order = 1;
    double      source         = 1.0;
    double      dirichlet      = 0.0;
    double      diffusivity    = 1.0;

    // Elasticity
    double young         = 1.0;
    double poisson_ratio = 0.3;
    double lambda        = std::numeric_limits<double>::quiet_NaN();
    double mu            = std::numeric_limits<double>::quiet_NaN();

    // Mesh motion
    double adapt_strength = 1.0;   // alpha in m = (1 + alpha*q/mean(q))^power
    double adapt_power    = 0.5;   // power
    int    max_iterations = 50;
    double relaxation     = 0.5;   // fraction of the elasticity step applied (0,1]
    double step_tol       = 1e-3;  // stop when max step / mean h < step_tol
    double min_det_ratio  = 0.05;  // no element shrinks below this fraction of its area
    int    max_backtracks = 10;

    // Output
    std::string output_prefix    = "adapted";
    std::string output_directory = ".";
    int         visit_frequency  = 1;
    int         precision        = 10;

    double Lambda() const;
    double Mu() const;
    bool Validate(std::string &message) const;
    };

    // Shows parameters, excluding comments
    bool LoadParams(const std::string &path, Params &params, std::string &error);
    void PrintParams(std::ostream &os, const Params &params);
}
