#pragma once

#include "mfem.hpp"

namespace adaptivity
{

// Solves -div(kappa * grad(u)) = f with Dirichlet conditions u = g
// on all external boundaries.
//
// Inputs: mesh, source f, boundary values g, and diffusion coefficient kappa.
// The GridFunction u provides the scalar finite element space.
//
// Output: u contains the numerical solution.
// Returns true if the linear solver converges.
bool SolvePoisson(
    mfem::Mesh& mesh,
    mfem::Coefficient& f,
    mfem::Coefficient& g,
    mfem::Coefficient& kappa,
    mfem::GridFunction& u
);

}