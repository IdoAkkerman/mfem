// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC. Produced
// at the Lawrence Livermore National Laboratory. All Rights reserved. See files
// LICENSE and NOTICE for details. LLNL-CODE-806117.
//
// This file is part of the MFEM library. For more information and source code
// availability visit https://mfem.org.
//
// MFEM is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license. We welcome feedback and contributions, see file
// CONTRIBUTING.md for details.

#ifndef MFEM_NURBS_TRANSFER
#define MFEM_NURBS_TRANSFER

#include "../config/config.hpp"
#include "transfer.hpp"
#include "../mesh/nurbs.hpp"

#include <memory>

namespace mfem
{

/** @brief Transfer between a NURBS space and a NURBS space on another NURBS
    mesh with the same patch topology and patch parameter domains, typically a
    high-order space and the linear space on a linear NURBS mesh created with
    Mesh::GetLinearNURBSMesh().

    The two spaces are related through the patch parameterization: a point
    with parameter @a u in patch @a p of one mesh corresponds to the point with
    the same parameter in patch @a p of the other mesh. The physical
    geometries of the two meshes may differ, e.g. the linear mesh interpolates
    a curved high-order mesh.

    The domain space (@a ho_fes) can have any order. The forward operator maps
    a field of the domain space to the range space (@a lo_fes) by one of two
    methods (see Method):

    - INTERPOLATION: the range field is the domain field evaluated at the
      nodes of the range space, i.e. at the knots of its (linear) knot
      vectors. A linear NURBS basis function is one at its own knot and zero
      at all others, so this is the nodal interpolant. It requires the range
      space to be of order 1. With a range mesh from GetLinearNURBSMesh(), the
      nodes are the points of the chosen NURBSPointSet. Linear functions of the
      physical coordinates are reproduced exactly (on the range mesh).

    - L2_PROJECTION: the range field u_r is the L2 projection, on the range
      mesh, of the domain field u (evaluated at the same parameter),
      M u_r = G u, with the global mass matrix M of the range space and the
      mixed mass matrix G_ij = (phi_i, psi_j) of the range basis functions
      phi_i and the domain basis functions psi_j. Both are integrated on the
      range mesh; G is integrated exactly in the parameter domain, by
      splitting the range elements at the knots of the domain space. M is
      inverted with CG. The range space can have any order.

    The backward operator maps a range field back to the domain space. It is
    B = (F^t M F)^{-1} F^t M, where F is the forward operator and M the global
    mass matrix of the range space. B is a left inverse of F, B F = I, if F has
    full column rank, which needs at least as many range DOFs as domain DOFs,
    as for a linear mesh from GetLinearNURBSMesh(). For INTERPOLATION F^t M F
    is assembled and inverted with CG (Jacobi preconditioner); for
    L2_PROJECTION it is G^t M^{-1} G and is applied matrix-free with inner CG
    solves.

    Parallel: if both spaces are ParFiniteElementSpace%s, the true-DOF
    operators are parallel operators (HypreParMatrix for the interpolation).
    The meshes may be partitioned independently; see ParMesh(const
    ParFiniteElementSpace&, Mesh&) for a range mesh with the same true-DOF
    distribution as the domain space. The construction uses the global patch
    structure: every rank stores global arrays of the size of the number of
    global DOFs of both spaces (weights and DOF numbering) and loops over the
    global patch DOFs, which does not scale to very large meshes.

    Vector spaces (vdim > 1) are supported, with the same vdim in both spaces;
    the transfer acts on each component. Only H1-type (scalar NURBSFECollection)
    spaces of conforming patch topologies are supported. */
class NURBSGridTransfer : public GridTransfer
{
public:
   /// The method of the forward (domain to range) transfer.
   enum class Method
   {
      INTERPOLATION, ///< Interpolation at the nodes of the (linear) range space
      L2_PROJECTION  ///< L2 projection on the range mesh
   };

protected:
   Method method;
   real_t rel_tol = 1e-14;
   real_t abs_tol = 0.0;
   int max_iter = 1000;
   int print_level = -1;

   class Data;
   std::unique_ptr<Data> data;

   OperatorHandle F_t, B_t; // true-dof forward and backward operators
   OperatorHandle F, B;     // local-dof forward and backward operators

   void Setup();
   void BuildInterpolation();
   void BuildMassMatrices();

public:
   /** @brief Construct the transfer from the NURBS space @a ho_fes (domain) to
       the NURBS space @a lo_fes (range) using @a method.

       Both spaces must use a scalar NURBSFECollection, and their meshes must
       have the same patch topology (in the same order) and patch parameter
       domains, e.g. the range mesh is ho_fes.GetMesh()->GetLinearNURBSMesh().
       Either both spaces are serial or both are parallel. */
   NURBSGridTransfer(FiniteElementSpace &ho_fes, FiniteElementSpace &lo_fes,
                     Method method = Method::INTERPOLATION);

   ~NURBSGridTransfer();

   /// Return the method of the forward transfer.
   Method GetMethod() const { return method; }

   /** @brief Set the tolerances, maximum number of iterations and print level
       of the CG solvers used by the L2 projection and the backward
       operator. Call before the operators are requested. */
   void SetSolverOptions(real_t rtol, real_t atol, int maxit, int print_lvl);

   /// Local-DOF forward operator, from @a ho_fes to @a lo_fes.
   const Operator &ForwardOperator() override;

   /// Local-DOF backward operator, from @a lo_fes to @a ho_fes.
   const Operator &BackwardOperator() override;

   /// True-DOF forward operator, from @a ho_fes to @a lo_fes.
   const Operator &TrueForwardOperator() override;

   /// True-DOF backward operator, from @a lo_fes to @a ho_fes.
   const Operator &TrueBackwardOperator() override;

   /** @brief Return the assembled true-DOF interpolation matrix (range true
       DOFs by domain true DOFs), whatever the method. It is a SparseMatrix in
       serial and a HypreParMatrix in parallel. Requires a range space of
       order 1. */
   const Operator &GetInterpolationMatrix();

   /** @brief Return the assembled true-DOF mixed mass matrix G (range true
       DOFs by domain true DOFs), see Method::L2_PROJECTION. */
   const Operator &GetMixedMassMatrix();

   /// Return the assembled true-DOF mass matrix of the range space.
   const Operator &GetMassMatrix();
};

/** @brief Return in @a gvals the values of the NURBS GridFunction @a gf at
    all global DOFs of its space, with the components of global (scalar) DOF
    @a g at gvals(g*vdim + c), c = 0..vdim-1. For a ParGridFunction, the
    values of the true DOFs are gathered on all ranks (collective). Sizes are
    those of the global NURBS space, see NURBSExtension::GetNTotalDof(). */
void GetGlobalNURBSValues(const GridFunction &gf, Vector &gvals);

/** @brief Return in @a gweights the weights of all global DOFs of the NURBS
    space @a fes. For a ParFiniteElementSpace, they are gathered on all ranks
    (collective). */
void GetGlobalNURBSWeights(const FiniteElementSpace &fes, Vector &gweights);

} // namespace mfem

#endif
