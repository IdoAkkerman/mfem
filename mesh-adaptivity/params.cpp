
#include "params.hpp"
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
#include <vector>

namespace adaptivity {
namespace {

struct Entry {
    std::string key;
    std::function<bool(const std::string &)> set;
    std::function<std::string()> get;
};

std::string Trim(const std::string &s) {
    const char *ws = " \t\r\n";
    const size_t a = s.find_first_not_of(ws);

    if (a == std::string::npos) {
        return "";
    }

    return s.substr(a, s.find_last_not_of(ws) - a + 1);
}

bool Parse(const std::string &s, std::string &v) {
    v = s;
    return !s.empty();
}

bool Parse(const std::string &s, int &v) {
    try {
        size_t n = 0;
        v = std::stoi(s, &n);
        return n == s.size();
    }
    catch (...) {
        return false;
    }
}

bool Parse(const std::string &s, double &v) {
    if (s == "auto" || s == "nan") {
        v = std::numeric_limits<double>::quiet_NaN();
        return true;
    }

    try {
        size_t n = 0;
        v = std::stod(s, &n);
        return n == s.size();
    }
    catch (...) {
        return false;
    }
}

std::string Str(const std::string &v) {
    return v;
}

std::string Str(int v) {
    return std::to_string(v);
}

std::string Str(double v) {
    if (std::isnan(v)) {
        return "auto";
    }

    std::ostringstream o;
    o << v;
    return o.str();
}

template <class T>
Entry Make(const std::string &key, T &ref) {
    return {
        key,
        [&ref](const std::string &s) { return Parse(s, ref); },
        [&ref]() { return Str(ref); }
    };
}

std::vector<Entry> Table(Params &p) {
    return {
        Make("mesh", p.mesh),
        Make("refinements", p.refinements),
        Make("solution_order", p.solution_order),
        Make("source", p.source),
        Make("dirichlet", p.dirichlet),
        Make("diffusivity", p.diffusivity),
        Make("young", p.young),
        Make("poisson_ratio", p.poisson_ratio),
        Make("lambda", p.lambda),
        Make("mu", p.mu),
        Make("adapt_strength", p.adapt_strength),
        Make("adapt_power", p.adapt_power),
        Make("max_iterations", p.max_iterations),
        Make("relaxation", p.relaxation),
        Make("step_tol", p.step_tol),
        Make("min_det_ratio", p.min_det_ratio),
        Make("max_backtracks", p.max_backtracks),
        Make("output_prefix", p.output_prefix),
        Make("output_directory", p.output_directory),
        Make("visit_frequency", p.visit_frequency),
        Make("precision", p.precision)
    };
}

}

double Params::Lambda() const {
    if (!std::isnan(lambda)) {
        return lambda;
    }

    return young * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
}

double Params::Mu() const {
    if (!std::isnan(mu)) {
        return mu;
    }

    return young / (2.0 * (1.0 + poisson_ratio));
}

bool Params::Validate(std::string &msg) const {
    auto bad = [&msg](const char *m) {
        msg = m;
        return false;
    };

    if (refinements < 0) {
        return bad("refinements must be >= 0");
    }

    if (solution_order < 1) {
        return bad("solution_order must be >= 1");
    }

    if (diffusivity <= 0.0) {
        return bad("diffusivity must be > 0");
    }

    if (std::isnan(lambda) || std::isnan(mu)) {
        if (young <= 0.0) {
            return bad("young must be > 0");
        }

        if (poisson_ratio <= -1.0 || poisson_ratio >= 0.5) {
            return bad("poisson_ratio must be in (-1, 0.5)");
        }
    }

    if (Mu() <= 0.0) {
        return bad("mu must be > 0");
    }

    if (adapt_strength < 0.0) {
        return bad("adapt_strength must be >= 0");
    }

    if (adapt_power <= 0.0) {
        return bad("adapt_power must be > 0");
    }

    if (max_iterations < 0) {
        return bad("max_iterations must be >= 0");
    }

    if (relaxation <= 0.0 || relaxation > 1.0) {
        return bad("relaxation must be in (0, 1]");
    }

    if (step_tol <= 0.0) {
        return bad("step_tol must be > 0");
    }

    if (min_det_ratio <= 0.0 || min_det_ratio >= 1.0) {
        return bad("min_det_ratio must be in (0, 1)");
    }

    if (max_backtracks < 0) {
        return bad("max_backtracks must be >= 0");
    }

    if (visit_frequency < 0) {
        return bad("visit_frequency must be >= 0");
    }

    if (precision < 1) {
        return bad("precision must be >= 1");
    }

    return true;
}

bool LoadParams(
    const std::string &path,
    Params &p,
    std::string &error
) {
    std::ifstream in(path);

    if (!in) {
        error = "cannot open parameter file '" + path + "'";
        return false;
    }

    const std::vector<Entry> table = Table(p);
    std::string line;
    int ln = 0;

    while (std::getline(in, line)) {
        ++ln;

        const size_t hash = line.find('#');

        if (hash != std::string::npos) {
            line.erase(hash);
        }

        line = Trim(line);

        if (line.empty()) {
            continue;
        }

        const std::string where =
            path + ":" + std::to_string(ln) + ": ";

        const size_t eq = line.find('=');

        if (eq == std::string::npos) {
            error = where + "expected 'key = value'";
            return false;
        }

        const std::string key = Trim(line.substr(0, eq));
        const std::string val = Trim(line.substr(eq + 1));

        bool found = false;

        for (const Entry &e : table) {
            if (e.key != key) {
                continue;
            }

            found = true;

            if (!e.set(val)) {
                error = where + "bad value '" + val +
                        "' for '" + key + "'";
                return false;
            }

            break;
        }

        if (!found) {
            error = where + "unknown key '" + key + "'";
            return false;
        }
    }

    return p.Validate(error);
}

void PrintParams(std::ostream &os, const Params &params) {
    Params copy = params;

    for (const Entry &e : Table(copy)) {
        os << "  " << e.key << " = " << e.get() << "\n";
    }
}

}
