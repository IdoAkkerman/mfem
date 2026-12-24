// Frozen copy of the original integrators (before the G1 refactor), used by
// rbvms_ls_hdiv_test to check that the refactored integrators are unchanged.

// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#ifndef RBVMS_LS_HDIV_SHARP_REF_HPP
#define RBVMS_LS_HDIV_SHARP_REF_HPP

#include "ref_integrator_hdiv.hpp"

#include <unordered_map>

/** Sharp interface versions of the integrators in integrator_hdiv.hpp, for a
    level set in a split linear space (H1Split_FECollection or
    H1SplitReduced_FECollection).

    The density and viscosity follow the sign of the level set
    (FluidProperties::sharp), so they jump at the interface. The elements cut
    by the interface use LinearCutIntRules, whose volume rules have no points on
    the interface and follow the jump. All dofs stay active in both fluids
    (one-fluid formulation). */
namespace RBVMS_HDiv_Ref
{

/** Cut integration rules of the elements or boundary faces of one mesh, for
    the level set given by its element dofs.

    The rules are kept per element and reused as long as the level set dofs of
    the element do not change, e.g. for the residual and the Jacobian of one
    Newton iteration. */
class CutRules
{
public:
   /// Constructor
   CutRules()
      : cut_rules(1, level_set, CutIntegrationRules::Region::BOTH) { }

   /** True if the level set with dofs @a phi changes sign in the element. A
       zero value counts as positive, as in LinearCutIntRules. The dofs of a
       split space bound its values, so no cut is missed. */
   static bool IsCut(const Vector &phi)
   { return phi.Min() < 0.0 && phi.Max() >= 0.0; }

   /** Rule of the given order for both sides of the interface, for the element
       or boundary face @a Tr. The level set is given by its dofs @a phi on the
       element @a el. For a boundary face, @a loc maps the face to this
       element. The rule is valid until the next call for the same @a Tr. */
   const IntegrationRule &GetVolumeRule(ElementTransformation &Tr,
                                        const FiniteElement &el,
                                        const Vector &phi, int order,
                                        IntegrationPointTransformation *loc
                                        = nullptr);

   /** Rule of the given order on the interface, with the arguments of
       GetVolumeRule(). Also returns the factors @a weights of
       LinearCutIntRules::GetSurfaceWeights(). */
   const IntegrationRule &GetSurfaceRule(ElementTransformation &Tr,
                                         const FiniteElement &el,
                                         const Vector &phi, int order,
                                         Vector &weights,
                                         IntegrationPointTransformation *loc
                                         = nullptr);

   /// Free the rules of @a Tr, if any, when it is no longer cut
   void Remove(const ElementTransformation &Tr) { entries.erase(Tr.ElementNo); }

   /// Reuse the rules while the level set is unchanged (default), or not
   void UseCache(bool use) { use_cache = use; }

   /// Number of rules built so far on this rank
   int GetNumBuilt() const { return num_built; }

   /// Time spent in this class so far on this rank, in seconds
   real_t GetTime() { return timer.RealTime(); }

private:
   /// Level set on one element, given by its dofs
   class ElementLevelSet : public Coefficient
   {
   private:
      const FiniteElement *el = nullptr;
      const Vector *dofs = nullptr;
      IntegrationPointTransformation *loc = nullptr;
      Vector shape;

   public:
      /// Set the element, the dofs and the map from face to element, if any
      void Set(const FiniteElement &el_, const Vector &dofs_,
               IntegrationPointTransformation *loc_)
      { el = &el_; dofs = &dofs_; loc = loc_; }

      /// Evaluate the level set
      real_t Eval(ElementTransformation &T,
                  const IntegrationPoint &ip) override;
   };

   /// Rules of one element and the level set dofs they were built for
   struct Entry
   {
      Vector phi;
      IntegrationRule volume, surface;
      Vector weights;
      int volume_order = -1, surface_order = -1; ///< -1: not built
   };

   ElementLevelSet level_set;
   LinearCutIntRules cut_rules;

   std::unordered_map<int, Entry> entries;
   bool use_cache = true;

   int num_built = 0;
   StopWatch timer;

   /// The entry of @a Tr, cleared if it was built for another level set
   Entry &GetEntry(const ElementTransformation &Tr, const Vector &phi);
};

/** RBVMSIntegrator with a sharp interface.

    The flow terms use the cut rules in cut elements, and the standard rule in
    all others. The level set terms do not depend on the fluid properties and
    always use IntegrationRules::GetSplitRule(). UseSplitRule() has no effect.

    The derivative of the momentum residual with respect to the level set is
    concentrated on the interface. For a residual integrand F_1 in fluid 1 and
    F_0 in fluid 0, and a change psi of the level set, it is the integral of
    (F_1 - F_0) psi/|grad phi| over the interface. It can be left out of the
    Jacobian with UseInterfaceJacobian(). */
class SharpRBVMSIntegrator : public RBVMSIntegrator
{
private:
   CutRules cut_rules;
   bool interface_jac = true;
   Vector jump;

   /// Rule of the flow terms
   const IntegrationRule &GetFlowRule(const Array<const FiniteElement *> &el,
                                      ElementTransformation &Tr,
                                      const Vector &phi);

public:
   /// Constructor, @a fluid_ must have FluidProperties::sharp set
   SharpRBVMSIntegrator(VectorCoefficient &force_,
                        const FluidProperties &fluid_);

   /// Include the interface term in the Jacobian (default), or not
   void UseInterfaceJacobian(bool use) { interface_jac = use; }

   /// Cut rules of the elements
   CutRules &GetCutRules() { return cut_rules; }

   /// Assemble the element interior residual vectors
   void AssembleElementVector(const Array<const FiniteElement *> &el,
                              ElementTransformation &Tr,
                              const Array<const Vector *> &elsol,
                              const Array<const Vector *> &elrate,
                              const Array<Vector *> &elvec) override;

   /// Assemble the element interior gradient matrices
   void AssembleElementGrad(const Array<const FiniteElement*> &el,
                            ElementTransformation &Tr,
                            const Array<const Vector *> &elsol,
                            const Array<const Vector *> &elrate,
                            const Array2D<DenseMatrix *> &elmats) override;
};

/** WeakBCIntegrator with a sharp interface: the boundary faces of cut elements
    use the cut rule of the face, all others the standard rule. The Jacobian has
    the same interface term as SharpRBVMSIntegrator, on the intersection of the
    interface and the boundary. UseSplitRule() has no effect.

    A face where the level set is zero everywhere counts as fluid 1, also if the
    element is in fluid 0. */
class SharpWeakBCIntegrator : public WeakBCIntegrator
{
private:
   CutRules cut_rules;
   bool interface_jac = true;
   Vector jump;

   /// Rule of the face terms
   const IntegrationRule &GetFaceRule(const Array<const FiniteElement *> &el,
                                      FaceElementTransformations &Tr,
                                      const Vector &phi);

public:
   /// Constructor, @a fluid_ must have FluidProperties::sharp set
   SharpWeakBCIntegrator(VectorCoefficient &sol_u,
                         const FluidProperties &fluid_);

   /// Include the interface term in the Jacobian (default), or not
   void UseInterfaceJacobian(bool use) { interface_jac = use; }

   /// Cut rules of the boundary faces
   CutRules &GetCutRules() { return cut_rules; }

   /// Assemble the boundary residual vectors
   void AssembleFaceVector(const Array<const FiniteElement *> &el1,
                           const Array<const FiniteElement *> &el2,
                           FaceElementTransformations &Tr,
                           const Array<const Vector *> &elsol,
                           const Array<const Vector *> &elrate,
                           const Array<Vector *> &elvec) override;

   /// Assemble the boundary gradient matrices
   void AssembleFaceGrad(const Array<const FiniteElement *>&el1,
                         const Array<const FiniteElement *>&el2,
                         FaceElementTransformations &Tr,
                         const Array<const Vector *> &elsol,
                         const Array<const Vector *> &elrate,
                         const Array2D<DenseMatrix *> &elmats) override;
};

/** Volume where the level set @a phi, in a split space, is positive, summed
    over all ranks. It is exact for affinely mapped elements. */
real_t ComputePositiveVolume(const ParGridFunction &phi);

/** Shift @a phi by a constant, the same on all ranks, so that the volume where
    it is positive equals @a volume up to the relative tolerance @a rtol. The
    shift is found with a bracketed secant (Illinois) iteration. If it does not
    converge in @a max_iter iterations, e.g. because @a phi is constant on a
    part of the domain, it gives a warning and uses the last shift. Returns the
    shift. */
real_t ShiftToVolume(real_t volume, real_t rtol, int max_iter,
                     ParGridFunction &phi);

} // namespace RBVMS_HDiv_Ref

#endif
