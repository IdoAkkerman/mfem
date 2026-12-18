#include "mfem.hpp"
#include <string>

namespace adaptivity {

class VisItOutput {
public:
    VisItOutput(mfem::Mesh &mesh, const std::string &prefix, const std::string &directory, int precision);
    void Add(const std::string &name, mfem::GridFunction &field);
    void Save(int cycle, double time);
    std::string FileHint() const;

private:
    mfem::VisItDataCollection dc_;
    std::string prefix_, dir_;
};

}
