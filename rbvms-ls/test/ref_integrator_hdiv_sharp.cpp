// Frozen copy of the original integrators (before the G1 refactor), used by
// rbvms_ls_hdiv_test to check that the refactored integrators are unchanged.

// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#include "ref_integrator_hdiv_sharp.hpp"

using namespace mfem;

namespace RBVMS_HDiv_Ref
{

// Evaluate the level set
real_t CutRules::ElementLevelSet::Eval(ElementTransformation &T,
                                       const IntegrationPoint &ip)
{
   shape.SetSize(el->GetDof());
   if (loc)
   {
      IntegrationPoint el_ip;
      loc->Transform(ip, el_ip);
      el->CalcShape(el_ip, shape);
   }
   else
   {
      el->CalcShape(ip, shape);
   }
   return shape*(*dofs);
}

// The entry of the element, cleared if it was built for another level set
CutRules::Entry &CutRules::GetEntry(const ElementTransformation &Tr,
                                    const Vector &phi)
{
   Entry &entry = entries[Tr.ElementNo];
   bool same = use_cache && entry.phi.Size() == phi.Size();
   for (int i = 0; same && i < phi.Size(); i++)
   {
      same = (entry.phi(i) == phi(i));
   }
   if (!same)
   {
      entry.phi = phi;
      entry.volume_order = entry.surface_order = -1;
   }
   return entry;
}

// Rule for both sides of the interface
const IntegrationRule &CutRules::GetVolumeRule(
   ElementTransformation &Tr, const FiniteElement &el, const Vector &phi,
   int order, IntegrationPointTransformation *loc)
{
   timer.Start();
   Entry &entry = GetEntry(Tr, phi);
   if (entry.volume_order != order)
   {
      level_set.Set(el, phi, loc);
      cut_rules.SetOrder(order);
      cut_rules.GetVolumeIntegrationRule(Tr, entry.volume);
      entry.volume_order = order;
      num_built++;
   }
   timer.Stop();
   return entry.volume;
}

// Rule on the interface
const IntegrationRule &CutRules::GetSurfaceRule(
   ElementTransformation &Tr, const FiniteElement &el, const Vector &phi,
   int order, Vector &weights, IntegrationPointTransformation *loc)
{
   timer.Start();
   Entry &entry = GetEntry(Tr, phi);
   if (entry.surface_order != order)
   {
      level_set.Set(el, phi, loc);
      cut_rules.SetOrder(order);
      cut_rules.GetSurfaceIntegrationRule(Tr, entry.surface);
      cut_rules.GetSurfaceWeights(Tr, entry.surface, entry.weights);
      entry.surface_order = order;
      num_built++;
   }
   weights = entry.weights;
   timer.Stop();
   return entry.surface;
}

// Constructor
SharpRBVMSIntegrator::SharpRBVMSIntegrator(VectorCoefficient &force_,
                                           const FluidProperties &fluid_)
   : RBVMSIntegrator(force_, fluid_)
{
   MFEM_VERIFY(fluid.sharp, "The fluid properties must be sharp");
}

// Rule of the flow terms
const IntegrationRule &SharpRBVMSIntegrator::GetFlowRule(
   const Array<const FiniteElement *> &el, ElementTransformation &Tr,
   const Vector &phi)
{
   const Geometry::Type geom = el[0]->GetGeomType();
   const int p = el[0]->GetOrder();
   if (!CutRules::IsCut(phi))
   {
      cut_rules.Remove(Tr);
      return GetRule(geom, p, false);
   }
   return cut_rules.GetVolumeRule(Tr, *el[2], phi, GetSplitRuleOrder(geom, p));
}

// Assemble the element interior residual vectors
void SharpRBVMSIntegrator::AssembleElementVector(
   const Array<const FiniteElement *> &el,
   ElementTransformation &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array<Vector *> &elvec)
{
   InitElement(el, Tr);
   for (int b = 0; b < 3; b++)
   {
      elvec[b]->SetSize(el[b]->GetDof());
      *elvec[b] = 0.0;
   }

   // Flow terms
   real_t p, phi, dphidt;
   const IntegrationRule &flow_ir = GetFlowRule(el, Tr, *elsol[2]);
   for (int i = 0; i < flow_ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = flow_ir.IntPoint(i);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight * Tr.Weight();

      EvalVelocity(el, Tr, elsol);
      EvalFlow(el, Tr, elsol, elrate, p);
      EvalLevelSet(el, Tr, elsol, elrate, phi, dphidt);
      const real_t rho = fluid.Rho(phi, grad_phi, Gij);
      const real_t mu = fluid.Mu(phi, grad_phi, Gij);
      AddMomentumResidual(w, rho, mu, p, *elvec[0]);
      elvec[1]->Add(-w*div_u, sh_p);
   }

   // Level set terms
   const IntegrationRule &ls_ir = GetRule(el[0]->GetGeomType(),
                                          el[0]->GetOrder(), true);
   for (int i = 0; i < ls_ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ls_ir.IntPoint(i);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight * Tr.Weight();

      EvalVelocity(el, Tr, elsol);
      EvalLevelSet(el, Tr, elsol, elrate, phi, dphidt);
      AddLevelSetResidual(w, dphidt, *elvec[2]);
   }
}

// Assemble the element interior gradient matrices
void SharpRBVMSIntegrator::AssembleElementGrad(
   const Array<const FiniteElement*> &el,
   ElementTransformation &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array2D<DenseMatrix *> &elmats)
{
   InitElement(el, Tr);
   for (int i = 0; i < 3; i++)
   {
      for (int j = 0; j < 3; j++)
      {
         elmats(i,j)->SetSize(el[i]->GetDof(), el[j]->GetDof());
         *elmats(i,j) = 0.0;
      }
   }

   // Flow terms, with the fluid properties fixed
   real_t p, phi, dphidt;
   const IntegrationRule &flow_ir = GetFlowRule(el, Tr, *elsol[2]);
   for (int i = 0; i < flow_ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = flow_ir.IntPoint(i);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight * Tr.Weight();

      EvalVelocity(el, Tr, elsol);
      EvalFlow(el, Tr, elsol, elrate, p);
      EvalLevelSet(el, Tr, elsol, elrate, phi, dphidt);
      const real_t rho = fluid.Rho(phi, grad_phi, Gij);
      const real_t mu = fluid.Mu(phi, grad_phi, Gij);
      AddFlowGrad(w, rho, mu, elmats);
   }

   // Momentum - level set: the jump of the momentum residual at the interface
   if (interface_jac && CutRules::IsCut(*elsol[2]))
   {
      const int order = GetSplitRuleOrder(el[0]->GetGeomType(),
                                          el[0]->GetOrder());
      Vector weights;
      const IntegrationRule &cut_ir =
         cut_rules.GetSurfaceRule(Tr, *el[2], *elsol[2], order, weights);
      jump.SetSize(el[0]->GetDof());
      for (int i = 0; i < cut_ir.GetNPoints(); i++)
      {
         const IntegrationPoint &ip = cut_ir.IntPoint(i);
         Tr.SetIntPoint(&ip);

         EvalVelocity(el, Tr, elsol);
         EvalFlow(el, Tr, elsol, elrate, p);
         EvalLevelSet(el, Tr, elsol, elrate, phi, dphidt);
         const real_t grad_norm = grad_phi.Norml2();
         // Level set zero on a whole sub-simplex: no derivative on this side
         if (grad_norm == 0.0) { continue; }
         const real_t w = ip.weight * weights(i) * Tr.Weight() / grad_norm;
         jump = 0.0;
         AddMomentumResidual(w, fluid.rho1, fluid.mu1, p, jump);
         AddMomentumResidual(-w, fluid.rho0, fluid.mu0, p, jump);
         AddMult_a_VWt(dt, jump, sh_phi, *elmats(0,2));
      }
   }

   // Level set terms
   const IntegrationRule &ls_ir = GetRule(el[0]->GetGeomType(),
                                          el[0]->GetOrder(), true);
   for (int i = 0; i < ls_ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ls_ir.IntPoint(i);
      Tr.SetIntPoint(&ip);
      const real_t w = ip.weight * Tr.Weight();

      EvalVelocity(el, Tr, elsol);
      EvalLevelSet(el, Tr, elsol, elrate, phi, dphidt);
      AddLevelSetGrad(w, dphidt, elmats);
   }
}

// Constructor
SharpWeakBCIntegrator::SharpWeakBCIntegrator(VectorCoefficient &sol_u,
                                             const FluidProperties &fluid_)
   : WeakBCIntegrator(sol_u, fluid_)
{
   MFEM_VERIFY(fluid.sharp, "The fluid properties must be sharp");
}

// Rule of the face terms
const IntegrationRule &SharpWeakBCIntegrator::GetFaceRule(
   const Array<const FiniteElement *> &el, FaceElementTransformations &Tr,
   const Vector &phi)
{
   const Geometry::Type geom = Tr.GetGeometryType();
   const int p = el[0]->GetOrder();
   if (!CutRules::IsCut(phi))
   {
      cut_rules.Remove(Tr);
      return GetRule(geom, p, false);
   }
   return cut_rules.GetVolumeRule(Tr, *el[2], phi, GetSplitRuleOrder(geom, p),
                                  &Tr.Loc1);
}

// Assemble the boundary residual vectors
void SharpWeakBCIntegrator::AssembleFaceVector(
   const Array<const FiniteElement *> &el1,
   const Array<const FiniteElement *> &el2,
   FaceElementTransformations &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array<Vector *> &elvec)
{
   AssembleVector(GetFaceRule(el1, Tr, *elsol[2]), el1, Tr, elsol, elvec);
}

// Assemble the boundary gradient matrices
void SharpWeakBCIntegrator::AssembleFaceGrad(
   const Array<const FiniteElement *> &el1,
   const Array<const FiniteElement *> &el2,
   FaceElementTransformations &Tr,
   const Array<const Vector *> &elsol,
   const Array<const Vector *> &elrate,
   const Array2D<DenseMatrix *> &elmats)
{
   AssembleGrad(GetFaceRule(el1, Tr, *elsol[2]), el1, Tr, elsol, elmats);

   if (!interface_jac || !CutRules::IsCut(*elsol[2])) { return; }

   // Jump of the residual, which is linear in the viscosity
   const int order = GetSplitRuleOrder(Tr.GetGeometryType(),
                                       el1[0]->GetOrder());
   Vector weights;
   const IntegrationRule &cut_ir =
      cut_rules.GetSurfaceRule(Tr, *el1[2], *elsol[2], order, weights,
                               &Tr.Loc1);
   jump.SetSize(el1[0]->GetDof());
   for (int i = 0; i < cut_ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = cut_ir.IntPoint(i);
      Tr.SetAllIntPoints(&ip);

      real_t mu;
      EvalFields(el1, Tr, elsol, mu);
      // The derivative of the cut position along the face needs the gradient
      // of the level set along the face only
      grad_phi.Add(-(grad_phi*nor), nor);
      const real_t grad_norm = grad_phi.Norml2();
      if (grad_norm == 0.0) { continue; } // as in SharpRBVMSIntegrator
      const real_t w = ip.weight * weights(i) * Tr.Weight() / grad_norm;
      jump = 0.0;
      AddResidual(w, fluid.mu1 - fluid.mu0, elsol, Tr, jump);
      AddMult_a_VWt(dt, jump, sh_phi, *elmats(0,2));
   }
}

// Volume where the level set is positive
real_t ComputePositiveVolume(const ParGridFunction &phi)
{
   const ParFiniteElementSpace &fes = *phi.ParFESpace();
   GridFunctionCoefficient phi_cf(&phi);
   LinearCutIntRules cut_rules(1, phi_cf);
   IntegrationRule ir;

   real_t volume = 0.0;
   for (int e = 0; e < fes.GetNE(); e++)
   {
      ElementTransformation &Tr = *fes.GetElementTransformation(e);
      cut_rules.SetOrder(std::max(1, Tr.OrderW()));
      cut_rules.GetVolumeIntegrationRule(Tr, ir);
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
         const IntegrationPoint &ip = ir.IntPoint(i);
         Tr.SetIntPoint(&ip);
         volume += ip.weight * Tr.Weight();
      }
   }
   MPI_Allreduce(MPI_IN_PLACE, &volume, 1, MPITypeMap<real_t>::mpi_type,
                 MPI_SUM, fes.GetComm());
   return volume;
}

// Shift the level set to the given volume
real_t ShiftToVolume(real_t volume, real_t rtol, int max_iter,
                     ParGridFunction &phi)
{
   ParGridFunction shifted(phi);
   // Volume error for the shift c, an increasing function of c
   auto error = [&](real_t c)
   {
      shifted = phi;
      shifted += c;
      return ComputePositiveVolume(shifted) - volume;
   };

   const real_t tol = rtol*volume;
   real_t a = 0.0, fa = error(a);
   if (std::abs(fa) <= tol) { return 0.0; }

   // Bracket the shift [a,b]. After 11 doublings |b| exceeds the largest level
   // set value, so the volume is zero or the whole domain.
   const real_t phi_max = GlobalLpNorm(infinity(), phi.Normlinf(),
                                       phi.ParFESpace()->GetComm());
   real_t step = (fa > 0.0 ? -1e-3 : 1e-3)*phi_max;
   real_t b = step, fb = error(b);
   int num_doubled = 0;
   while (fa*fb > 0.0 && std::abs(fb) > tol)
   {
      MFEM_VERIFY(num_doubled++ < 11, "No shift found for volume " << volume);
      a = b; fa = fb;
      step *= 2.0;
      b += step;
      fb = error(b);
   }

   // Illinois iteration: regula falsi, with the function value halved at an
   // end point that is kept twice in a row
   real_t c = b, fc = fb;
   for (int it = 0; it < max_iter && std::abs(fc) > tol; it++)
   {
      c = (a*fb - b*fa)/(fb - fa);
      fc = error(c);
      if (fc*fb <= 0.0) { a = b; fa = fb; }
      else { fa *= 0.5; }
      b = c; fb = fc;
   }
   if (std::abs(fc) > tol && Mpi::Root())
   {
      MFEM_WARNING("Volume correction not converged, error " << fc);
   }
   phi += c;
   return c;
}

} // namespace RBVMS_HDiv_Ref
