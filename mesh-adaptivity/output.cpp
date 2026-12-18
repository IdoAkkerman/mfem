#include "output.hpp"

namespace adaptivity {

VisItOutput::VisItOutput(mfem::Mesh &mesh, const std::string &prefix, const std::string &directory, int precision) : dc_(prefix, &mesh), prefix_(prefix), dir_(directory) {
    dc_.SetPrefixPath(directory);
    dc_.SetPrecision(precision);
}

void VisItOutput::Add(const std::string &name, mfem::GridFunction &field) {
    dc_.RegisterField(name, &field);
}

void VisItOutput::Save(int cycle, double time) {
    dc_.SetCycle(cycle);
    dc_.SetTime(time);
    dc_.Save();
}

std::string VisItOutput::FileHint() const {
    return dir_ + "/" + prefix_ + "_*.mfem_root";
}

}
