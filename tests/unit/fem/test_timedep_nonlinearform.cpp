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

#include "mfem.hpp"
#include "unit_tests.hpp"

using namespace mfem;

namespace timedep_nonlinearform
{

// Time step used in all tests. The state seen by the integrators is
// x = x0 + dt*k, where k is the rate (the unknown of the form).
constexpr real_t dt = 0.25;

/** Scalar residual that is nonlinear in both the state u = x0 + dt*k and the
    rate k:

       R_i = (phi_i, (1 + u^2) k + k^3) + (grad phi_i, grad u).

    Its gradient with respect to the rate is

       dR_i/dk_j = (phi_i, (2 u dt k + 1 + u^2 + 3 k^2) phi_j)
                   + dt (grad phi_i, grad phi_j).

    The rate dependence makes the gradient sensitive to the rate it is
    evaluated at, and the state dependence makes it sensitive to the state. */
class RateNonlinearIntegrator : public TimeDepNonlinearFormIntegrator
{
   Vector shape, gradu;
   DenseMatrix dshape;

   const IntegrationRule &GetRule(const FiniteElement &el)
   {
      return IntRules.Get(el.GetGeomType(), 3*el.GetOrder() + 2);
   }

public:
   /// Energy (u + 2 k, 1), linear but distinct in the state and the rate.
   real_t GetElementEnergy(const FiniteElement &el, ElementTransformation &Tr,
                           const Vector &elfun, const Vector &elrate) override
   {
      shape.SetSize(el.GetDof());
      real_t energy = 0.0;
      const IntegrationRule &ir = GetRule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr.SetIntPoint(&ip);
         el.CalcPhysShape(Tr, shape);
         energy += ip.weight*Tr.Weight()*(shape*elfun + 2.0*(shape*elrate));
      }
      return energy;
   }

   void AssembleElementVector(const FiniteElement &el,
                              ElementTransformation &Tr,
                              const Vector &elfun, const Vector &elrate,
                              Vector &elvect) override
   {
      const int nd = el.GetDof(), dim = Tr.GetSpaceDim();
      shape.SetSize(nd);
      dshape.SetSize(nd, dim);
      gradu.SetSize(dim);
      elvect.SetSize(nd);
      elvect = 0.0;

      const IntegrationRule &ir = GetRule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr.SetIntPoint(&ip);
         el.CalcPhysShape(Tr, shape);
         el.CalcPhysDShape(Tr, dshape);
         const real_t w = ip.weight*Tr.Weight();
         const real_t u = shape*elfun, k = shape*elrate;
         dshape.MultTranspose(elfun, gradu);

         elvect.Add(w*((1.0 + u*u)*k + k*k*k), shape);
         dshape.AddMult(gradu, elvect, w);
      }
   }

   void AssembleElementGrad(const FiniteElement &el,
                            ElementTransformation &Tr,
                            const Vector &elfun, const Vector &elrate,
                            DenseMatrix &elmat) override
   {
      const int nd = el.GetDof(), dim = Tr.GetSpaceDim();
      shape.SetSize(nd);
      dshape.SetSize(nd, dim);
      elmat.SetSize(nd);
      elmat = 0.0;

      const IntegrationRule &ir = GetRule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr.SetIntPoint(&ip);
         el.CalcPhysShape(Tr, shape);
         el.CalcPhysDShape(Tr, dshape);
         const real_t w = ip.weight*Tr.Weight();
         const real_t u = shape*elfun, k = shape*elrate;

         AddMult_a_VVt(w*(2.0*u*dt*k + 1.0 + u*u + 3.0*k*k), shape, elmat);
         AddMult_a_AAt(w*dt, dshape, elmat);
      }
   }
};

/** Two-field version of RateNonlinearIntegrator with coupling, for the
    states u = u0 + dt*ku, v = v0 + dt*kv:

       R_u = (phi, (1 + v^2) ku + ku^3) + (grad phi, grad u),
       R_v = (psi, (1 + u^2) kv + ku kv) + (grad psi, grad v). */
class BlockRateNonlinearIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
   Vector shape_u, shape_v, grad_u, grad_v;
   DenseMatrix dshape_u, dshape_v;

   const IntegrationRule &GetRule(const Array<const FiniteElement *> &el)
   {
      const int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
      return IntRules.Get(el[0]->GetGeomType(), 3*order + 2);
   }

public:
   /// Energy (u + 2 ku + 3 v + 4 kv, 1), linear but distinct in each argument.
   real_t GetElementEnergy(const Array<const FiniteElement *> &el,
                           ElementTransformation &Tr,
                           const Array<const Vector *> &elfun,
                           const Array<const Vector *> &elrate) override
   {
      shape_u.SetSize(el[0]->GetDof());
      shape_v.SetSize(el[1]->GetDof());
      real_t energy = 0.0;
      const IntegrationRule &ir = GetRule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr.SetIntPoint(&ip);
         el[0]->CalcPhysShape(Tr, shape_u);
         el[1]->CalcPhysShape(Tr, shape_v);
         energy += ip.weight*Tr.Weight()*
                   (shape_u*(*elfun[0]) + 2.0*(shape_u*(*elrate[0])) +
                    3.0*(shape_v*(*elfun[1])) + 4.0*(shape_v*(*elrate[1])));
      }
      return energy;
   }

   void AssembleElementVector(const Array<const FiniteElement *> &el,
                              ElementTransformation &Tr,
                              const Array<const Vector *> &elfun,
                              const Array<const Vector *> &elrate,
                              const Array<Vector *> &elvec) override
   {
      const int ndu = el[0]->GetDof(), ndv = el[1]->GetDof();
      const int dim = Tr.GetSpaceDim();
      shape_u.SetSize(ndu); dshape_u.SetSize(ndu, dim); grad_u.SetSize(dim);
      shape_v.SetSize(ndv); dshape_v.SetSize(ndv, dim); grad_v.SetSize(dim);
      elvec[0]->SetSize(ndu); *elvec[0] = 0.0;
      elvec[1]->SetSize(ndv); *elvec[1] = 0.0;

      const IntegrationRule &ir = GetRule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr.SetIntPoint(&ip);
         el[0]->CalcPhysShape(Tr, shape_u);
         el[0]->CalcPhysDShape(Tr, dshape_u);
         el[1]->CalcPhysShape(Tr, shape_v);
         el[1]->CalcPhysDShape(Tr, dshape_v);
         const real_t w = ip.weight*Tr.Weight();
         const real_t u = shape_u*(*elfun[0]), ku = shape_u*(*elrate[0]);
         const real_t v = shape_v*(*elfun[1]), kv = shape_v*(*elrate[1]);
         dshape_u.MultTranspose(*elfun[0], grad_u);
         dshape_v.MultTranspose(*elfun[1], grad_v);

         elvec[0]->Add(w*((1.0 + v*v)*ku + ku*ku*ku), shape_u);
         dshape_u.AddMult(grad_u, *elvec[0], w);
         elvec[1]->Add(w*((1.0 + u*u)*kv + ku*kv), shape_v);
         dshape_v.AddMult(grad_v, *elvec[1], w);
      }
   }

   void AssembleElementGrad(const Array<const FiniteElement *> &el,
                            ElementTransformation &Tr,
                            const Array<const Vector *> &elfun,
                            const Array<const Vector *> &elrate,
                            const Array2D<DenseMatrix *> &elmats) override
   {
      const int ndu = el[0]->GetDof(), ndv = el[1]->GetDof();
      const int dim = Tr.GetSpaceDim();
      shape_u.SetSize(ndu); dshape_u.SetSize(ndu, dim);
      shape_v.SetSize(ndv); dshape_v.SetSize(ndv, dim);
      elmats(0,0)->SetSize(ndu, ndu); *elmats(0,0) = 0.0;
      elmats(0,1)->SetSize(ndu, ndv); *elmats(0,1) = 0.0;
      elmats(1,0)->SetSize(ndv, ndu); *elmats(1,0) = 0.0;
      elmats(1,1)->SetSize(ndv, ndv); *elmats(1,1) = 0.0;

      const IntegrationRule &ir = GetRule(el);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         Tr.SetIntPoint(&ip);
         el[0]->CalcPhysShape(Tr, shape_u);
         el[0]->CalcPhysDShape(Tr, dshape_u);
         el[1]->CalcPhysShape(Tr, shape_v);
         el[1]->CalcPhysDShape(Tr, dshape_v);
         const real_t w = ip.weight*Tr.Weight();
         const real_t u = shape_u*(*elfun[0]), ku = shape_u*(*elrate[0]);
         const real_t v = shape_v*(*elfun[1]), kv = shape_v*(*elrate[1]);

         AddMult_a_VVt(w*(1.0 + v*v + 3.0*ku*ku), shape_u, *elmats(0,0));
         AddMult_a_AAt(w*dt, dshape_u, *elmats(0,0));
         AddMult_a_VWt(w*2.0*v*dt*ku, shape_u, shape_v, *elmats(0,1));
         AddMult_a_VWt(w*(2.0*u*dt*kv + kv), shape_v, shape_u, *elmats(1,0));
         AddMult_a_VVt(w*(1.0 + u*u + ku), shape_v, *elmats(1,1));
         AddMult_a_AAt(w*dt, dshape_v, *elmats(1,1));
      }
   }
};

/** Returns the element state (mode 0), the element rate (mode 1) or ones
    (mode 2). Assembled, mode 2 gives the dof multiplicity m, and modes 0 and 1
    give m*(x0 + dt*k) and m*k, which pins down the state/rate convention.
    This holds for spaces whose prolongation only copies dofs (no hanging
    nodes). */
class ConventionIntegrator : public TimeDepNonlinearFormIntegrator
{
public:
   int mode = 0;

   void AssembleElementVector(const FiniteElement &el,
                              ElementTransformation &Tr,
                              const Vector &elfun, const Vector &elrate,
                              Vector &elvect) override
   {
      if (mode == 0) { elvect = elfun; }
      else if (mode == 1) { elvect = elrate; }
      else { elvect.SetSize(el.GetDof()); elvect = 1.0; }
   }
};

/** Computes the gradient action J(k)*v and the central difference
    (R(k + eps v) - R(k - eps v))/(2 eps). As in a Newton step, R(k) is
    evaluated right before the gradient. */
void GradientAndFD(const Operator &form, const Vector &k, const Vector &v,
                   Vector &Jv, Vector &fd)
{
   const real_t eps = 1e-5;
   const int n = k.Size();
   Vector kp(n), km(n), rp(n), rm(n), r(n);
   add(k, eps, v, kp);
   add(k, -eps, v, km);
   form.Mult(kp, rp);
   form.Mult(km, rm);
   fd.SetSize(n);
   subtract(rp, rm, fd);
   fd /= 2.0*eps;

   form.Mult(k, r);
   Jv.SetSize(n);
   form.GetGradient(k).Mult(v, Jv);
}

/// Random vector with entries in [-1/2, 1/2).
Vector RandomVector(int n, int seed)
{
   Vector r(n);
   r.Randomize(seed);
   r -= 0.5;
   return r;
}

/// Quadrilateral mesh with two elements refined nonconformingly.
Mesh MakeNCMesh(int n)
{
   Mesh mesh = Mesh::MakeCartesian2D(n, n, Element::QUADRILATERAL);
   mesh.EnsureNCMesh();
   Array<int> refs({0, n + 1});
   mesh.GeneralRefinement(refs);
   return mesh;
}

/// NURBS square with uniformly refined knot vectors.
Mesh MakeNURBSMesh(int ref)
{
   Mesh mesh("../../data/square-nurbs.mesh", 1, 1);
   for (int i = 0; i < ref; i++) { mesh.UniformRefinement(); }
   return mesh;
}

real_t SerialGradientError(FiniteElementSpace &fes)
{
   TimeDepNonlinearForm form(&fes);
   form.AddTimeDepDomainIntegrator(new RateNonlinearIntegrator);

   const int n = fes.GetTrueVSize();
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(RandomVector(n, 1));
   Vector k = RandomVector(n, 2), v = RandomVector(n, 3), Jv, fd;

   GradientAndFD(form, k, v, Jv, fd);
   Jv -= fd;
   return Jv.Norml2()/fd.Norml2();
}

real_t SerialBlockGradientError(FiniteElementSpace &fes_u,
                                FiniteElementSpace &fes_v)
{
   Array<FiniteElementSpace *> fes({&fes_u, &fes_v});
   BlockTimeDepNonlinearForm form(fes);
   form.AddTimeDepDomainIntegrator(new BlockRateNonlinearIntegrator);

   const int n = form.Width();
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(RandomVector(n, 1));
   Vector k = RandomVector(n, 2), v = RandomVector(n, 3), Jv, fd;

   GradientAndFD(form, k, v, Jv, fd);
   Jv -= fd;
   return Jv.Norml2()/fd.Norml2();
}

void SerialConvention(FiniteElementSpace &fes)
{
   TimeDepNonlinearForm form(&fes);
   ConventionIntegrator *integ = new ConventionIntegrator;
   form.AddTimeDepDomainIntegrator(integ);

   const int n = fes.GetTrueVSize();
   const Vector x0 = RandomVector(n, 1), k = RandomVector(n, 2);
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(x0);

   Vector m(n), y(n), ref(n);
   integ->mode = 2;
   form.Mult(k, m);

   integ->mode = 0;
   form.Mult(k, y);
   add(x0, dt, k, ref);
   ref *= m;
   ref -= y;
   REQUIRE(ref.Normlinf() == MFEM_Approx(0.0));

   integ->mode = 1;
   form.Mult(k, y);
   ref = k;
   ref *= m;
   ref -= y;
   REQUIRE(ref.Normlinf() == MFEM_Approx(0.0));
}

/** Unit square with domain attribute 2 for x > 1/2 (area 1/2). The four
    sides have boundary attributes 1 to 4 (length 1 each). */
Mesh MakeTwoAttributeMesh(int n)
{
   Mesh mesh = Mesh::MakeCartesian2D(n, n, Element::QUADRILATERAL);
   Vector center;
   for (int i = 0; i < mesh.GetNE(); i++)
   {
      mesh.GetElementCenter(i, center);
      if (center(0) > 0.5) { mesh.SetAttribute(i, 2); }
   }
   mesh.SetAttributes();
   return mesh;
}

/** For a constant state u and rate k, RateNonlinearIntegrator gives
    R_i = g (phi_i, 1) with g = (1 + u^2) k + k^3. */
real_t RateDensity(real_t u, real_t k) { return (1.0 + u*u)*k + k*k*k; }

/** RateNonlinearIntegrator as a domain integrator restricted to attribute 2
    (area 1/2) and as a boundary integrator restricted to boundary attribute 2
    (length 1). With constant state and rate, the residual sums to 1.5 g.
    @a sum reduces a true-dof vector (globally in parallel). */
template <typename FormT, typename FesT, typename SumT>
void CheckMarkers(FesT &fes, SumT sum)
{
   Array<int> dom_marker({0, 1}), bdr_marker({0, 1, 0, 0});
   FormT form(&fes);
   form.AddTimeDepDomainIntegrator(new RateNonlinearIntegrator, dom_marker);
   form.AddTimeDepBoundaryIntegrator(new RateNonlinearIntegrator, bdr_marker);

   const int n = fes.GetTrueVSize();
   const real_t c0 = 0.3, k0 = -0.7;
   Vector x0(n), k(n), r(n);
   x0 = c0;
   k = k0;
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(x0);
   form.Mult(k, r);
   REQUIRE(sum(r) == MFEM_Approx(1.5*RateDensity(c0 + dt*k0, k0)));
}

/** Shape functions of the jump on a face: s = (shape1, -shape2) on interior
    (and shared) faces and s = shape1 on boundary faces. */
void CalcJumpShape(const FiniteElement &el1, const FiniteElement &el2,
                   FaceElementTransformations &Tr, const IntegrationPoint &ip,
                   Vector &shape2, Vector &s)
{
   Tr.SetAllIntPoints(&ip);
   const int nd1 = el1.GetDof();
   const int nd2 = (Tr.Elem2No >= 0) ? el2.GetDof() : 0;
   s.SetSize(nd1 + nd2);
   Vector shape1(s.GetData(), nd1);
   el1.CalcShape(Tr.GetElement1IntPoint(), shape1);
   if (nd2 > 0)
   {
      shape2.SetSize(nd2);
      el2.CalcShape(Tr.GetElement2IntPoint(), shape2);
      for (int i = 0; i < nd2; i++) { s(nd1 + i) = -shape2(i); }
   }
}

const IntegrationRule &GetFaceRule(const FiniteElement &el1,
                                   const FiniteElement &el2,
                                   FaceElementTransformations &Tr)
{
   const int order = std::max(el1.GetOrder(), el2.GetOrder());
   return IntRules.Get(Tr.GetGeometryType(), 3*order + 2);
}

/** Face residual in terms of the jumps [u] and [k] of the state and the rate
    (on boundary faces: their traces):

       R_i = <[phi_i], g>,  g = (1 + [u]^2) [k] + [k]^3 + [u],

    with gradient dR_i/dk_j = <[phi_i], dg [phi_j]>,
    dg = 2 [u] dt [k] + 1 + [u]^2 + 3 [k]^2 + dt. */
class FaceRateIntegrator : public TimeDepNonlinearFormIntegrator
{
   Vector shape2, s;

public:
   static real_t Density(real_t u, real_t k)
   { return (1.0 + u*u)*k + k*k*k + u; }

   void AssembleFaceVector(const FiniteElement &el1, const FiniteElement &el2,
                           FaceElementTransformations &Tr,
                           const Vector &elfun, const Vector &elrate,
                           Vector &elvect) override
   {
      const IntegrationRule &ir = GetFaceRule(el1, el2, Tr);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         CalcJumpShape(el1, el2, Tr, ip, shape2, s);
         if (q == 0) { elvect.SetSize(s.Size()); elvect = 0.0; }
         const real_t ju = s*elfun, jk = s*elrate;
         elvect.Add(ip.weight*Tr.Weight()*Density(ju, jk), s);
      }
   }

   void AssembleFaceGrad(const FiniteElement &el1, const FiniteElement &el2,
                         FaceElementTransformations &Tr,
                         const Vector &elfun, const Vector &elrate,
                         DenseMatrix &elmat) override
   {
      const IntegrationRule &ir = GetFaceRule(el1, el2, Tr);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         CalcJumpShape(el1, el2, Tr, ip, shape2, s);
         if (q == 0) { elmat.SetSize(s.Size()); elmat = 0.0; }
         const real_t ju = s*elfun, jk = s*elrate;
         const real_t dg = 2.0*ju*dt*jk + 1.0 + ju*ju + 3.0*jk*jk + dt;
         AddMult_a_VVt(ip.weight*Tr.Weight()*dg, s, elmat);
      }
   }
};

/** Two-field face residual in terms of the jumps (traces on boundary faces):

       R_u = <[phi], (1 + [v]^2) [ku] + [ku]^3 + [u]>,
       R_v = <[psi], [kv] + [ku]^2 [kv] + [v]>.

    Both densities are odd in the jumps, so the residual does not depend on
    which element is Elem1 (needed for shared faces in parallel). */
class BlockFaceRateIntegrator : public BlockTimeDepNonlinearFormIntegrator
{
   Vector shape2, s_u, s_v;

   void CalcShapes(const Array<const FiniteElement *> &el1,
                   const Array<const FiniteElement *> &el2,
                   FaceElementTransformations &Tr, const IntegrationPoint &ip)
   {
      CalcJumpShape(*el1[0], *el2[0], Tr, ip, shape2, s_u);
      CalcJumpShape(*el1[1], *el2[1], Tr, ip, shape2, s_v);
   }

   const IntegrationRule &GetRule(const Array<const FiniteElement *> &el1,
                                  FaceElementTransformations &Tr)
   {
      const int order = std::max(el1[0]->GetOrder(), el1[1]->GetOrder());
      return IntRules.Get(Tr.GetGeometryType(), 3*order + 2);
   }

public:
   void AssembleFaceVector(const Array<const FiniteElement *> &el1,
                           const Array<const FiniteElement *> &el2,
                           FaceElementTransformations &Tr,
                           const Array<const Vector *> &elfun,
                           const Array<const Vector *> &elrate,
                           const Array<Vector *> &elvect) override
   {
      const IntegrationRule &ir = GetRule(el1, Tr);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         CalcShapes(el1, el2, Tr, ip);
         if (q == 0)
         {
            elvect[0]->SetSize(s_u.Size()); *elvect[0] = 0.0;
            elvect[1]->SetSize(s_v.Size()); *elvect[1] = 0.0;
         }
         const real_t w = ip.weight*Tr.Weight();
         const real_t ju = s_u*(*elfun[0]), jku = s_u*(*elrate[0]);
         const real_t jv = s_v*(*elfun[1]), jkv = s_v*(*elrate[1]);
         elvect[0]->Add(w*((1.0 + jv*jv)*jku + jku*jku*jku + ju), s_u);
         elvect[1]->Add(w*(jkv + jku*jku*jkv + jv), s_v);
      }
   }

   void AssembleFaceGrad(const Array<const FiniteElement *> &el1,
                         const Array<const FiniteElement *> &el2,
                         FaceElementTransformations &Tr,
                         const Array<const Vector *> &elfun,
                         const Array<const Vector *> &elrate,
                         const Array2D<DenseMatrix *> &elmats) override
   {
      const IntegrationRule &ir = GetRule(el1, Tr);
      for (int q = 0; q < ir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir.IntPoint(q);
         CalcShapes(el1, el2, Tr, ip);
         const int nu = s_u.Size(), nv = s_v.Size();
         if (q == 0)
         {
            elmats(0,0)->SetSize(nu, nu); *elmats(0,0) = 0.0;
            elmats(0,1)->SetSize(nu, nv); *elmats(0,1) = 0.0;
            elmats(1,0)->SetSize(nv, nu); *elmats(1,0) = 0.0;
            elmats(1,1)->SetSize(nv, nv); *elmats(1,1) = 0.0;
         }
         const real_t w = ip.weight*Tr.Weight();
         const real_t jku = s_u*(*elrate[0]);
         const real_t jv = s_v*(*elfun[1]), jkv = s_v*(*elrate[1]);
         AddMult_a_VVt(w*(1.0 + jv*jv + 3.0*jku*jku + dt), s_u, *elmats(0,0));
         AddMult_a_VWt(w*2.0*jv*dt*jku, s_u, s_v, *elmats(0,1));
         AddMult_a_VWt(w*2.0*jku*jkv, s_v, s_u, *elmats(1,0));
         AddMult_a_VVt(w*(1.0 + jku*jku + dt), s_v, *elmats(1,1));
      }
   }
};

/** Gradient error with domain and interior face terms, or boundary face
    terms if @a boundary is true. */
real_t SerialFaceGradientError(FiniteElementSpace &fes, bool boundary = false)
{
   TimeDepNonlinearForm form(&fes);
   form.AddTimeDepDomainIntegrator(new RateNonlinearIntegrator);
   if (boundary) { form.AddTimeDepBdrFaceIntegrator(new FaceRateIntegrator); }
   else { form.AddTimeDepInteriorFaceIntegrator(new FaceRateIntegrator); }

   const int n = fes.GetTrueVSize();
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(RandomVector(n, 1));
   Vector k = RandomVector(n, 2), v = RandomVector(n, 3), Jv, fd;

   GradientAndFD(form, k, v, Jv, fd);
   Jv -= fd;
   return Jv.Norml2()/fd.Norml2();
}

/// Block version of SerialFaceGradientError().
real_t SerialBlockFaceGradientError(FiniteElementSpace &fes_u,
                                    FiniteElementSpace &fes_v)
{
   Array<FiniteElementSpace *> fes({&fes_u, &fes_v});
   BlockTimeDepNonlinearForm form(fes);
   form.AddTimeDepDomainIntegrator(new BlockRateNonlinearIntegrator);
   form.AddTimeDepInteriorFaceIntegrator(new BlockFaceRateIntegrator);

   const int n = form.Width();
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(RandomVector(n, 1));
   Vector k = RandomVector(n, 2), v = RandomVector(n, 3), Jv, fd;

   GradientAndFD(form, k, v, Jv, fd);
   Jv -= fd;
   return Jv.Norml2()/fd.Norml2();
}

/** Boundary face terms with constant state u and rate k: FaceRateIntegrator
    on all boundary faces sums to 4 g (the four unit sides), restricted to
    boundary attribute 2 it sums to g, with g = FaceRateIntegrator::Density.
    @a sum reduces a true-dof vector (globally in parallel). */
template <typename FormT, typename FesT, typename SumT>
void CheckBdrFaces(FesT &fes, SumT sum)
{
   Array<int> bdr_marker({0, 1, 0, 0});
   FormT form(&fes), form_m(&fes);
   form.AddTimeDepBdrFaceIntegrator(new FaceRateIntegrator);
   form_m.AddTimeDepBdrFaceIntegrator(new FaceRateIntegrator, bdr_marker);

   const int n = fes.GetTrueVSize();
   const real_t c0 = 0.3, k0 = -0.7;
   const real_t g = FaceRateIntegrator::Density(c0 + dt*k0, k0);
   Vector x0(n), k(n), r(n);
   x0 = c0;
   k = k0;
   for (FormT *f : {&form, &form_m})
   {
      f->SetTimeAndStep(0.0, dt);
      f->SetInitialSolution(x0);
   }
   form.Mult(k, r);
   REQUIRE(sum(r) == MFEM_Approx(4.0*g));
   form_m.Mult(k, r);
   REQUIRE(sum(r) == MFEM_Approx(g));
}

/** BlockRateNonlinearIntegrator as a boundary integrator with constant states
    u, v and rates ku, kv: the two blocks of the residual sum to
    4 ((1 + v^2) ku + ku^3) and 4 ((1 + u^2) kv + ku kv). */
template <typename FormT, typename FesT, typename SumT>
void CheckBlockBdr(Array<FesT *> &fes, SumT sum)
{
   FormT form(fes);
   form.AddTimeDepBoundaryIntegrator(new BlockRateNonlinearIntegrator);

   const real_t cu = 0.3, cv = -0.2, ku = -0.7, kv = 0.4;
   const real_t u = cu + dt*ku, v = cv + dt*kv;
   BlockVector x0(form.GetBlockTrueOffsets()), k(form.GetBlockTrueOffsets());
   BlockVector r(form.GetBlockTrueOffsets());
   x0.GetBlock(0) = cu;
   x0.GetBlock(1) = cv;
   k.GetBlock(0) = ku;
   k.GetBlock(1) = kv;
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(x0);
   form.Mult(k, r);
   REQUIRE(sum(r.GetBlock(0)) == MFEM_Approx(4.0*((1.0 + v*v)*ku + ku*ku*ku)));
   REQUIRE(sum(r.GetBlock(1)) == MFEM_Approx(4.0*((1.0 + u*u)*kv + ku*kv)));
}

/** Energy of BlockRateNonlinearIntegrator for constant states and rates on
    the unit square: u + 2 ku + 3 v + 4 kv, with u = cu + dt ku and
    v = cv + dt kv. GetEnergy is global in parallel. */
template <typename FormT, typename FesT>
void CheckBlockEnergy(Array<FesT *> &fes)
{
   FormT form(fes);
   form.AddTimeDepDomainIntegrator(new BlockRateNonlinearIntegrator);

   const real_t cu = 0.3, cv = -0.2, ku = -0.7, kv = 0.4;
   const real_t u = cu + dt*ku, v = cv + dt*kv;
   BlockVector x0(form.GetBlockTrueOffsets()), k(form.GetBlockTrueOffsets());
   x0.GetBlock(0) = cu;
   x0.GetBlock(1) = cv;
   k.GetBlock(0) = ku;
   k.GetBlock(1) = kv;
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(x0);
   REQUIRE(form.GetEnergy(k) == MFEM_Approx(u + 2.0*ku + 3.0*v + 4.0*kv));
}

/** Energy of RateNonlinearIntegrator for a constant state and rate on the
    unit square: u + 2 k, with u = c + dt k. GetEnergy is global in
    parallel. */
template <typename FormT, typename FesT>
void CheckEnergy(FesT &fes)
{
   FormT form(&fes);
   form.AddTimeDepDomainIntegrator(new RateNonlinearIntegrator);

   const real_t c = 0.3, k0 = -0.7;
   Vector x0(fes.GetTrueVSize()), k(fes.GetTrueVSize());
   x0 = c;
   k = k0;
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(x0);
   REQUIRE(form.GetEnergy(k) == MFEM_Approx(c + dt*k0 + 2.0*k0));
}

/** Gradient error of StabilizedCDRIntegrator without stabilization, with
    non-unit mass and nonzero reaction, diffusion and force. */
real_t CDRGradientError(FiniteElementSpace &fes)
{
   ConstantCoefficient mass(2.0), diff(0.1), react(0.7), force(1.0);
   Vector a({1.0, 0.5});
   VectorConstantCoefficient conv(a);

   TimeDepNonlinearForm form(&fes);
   form.AddTimeDepDomainIntegrator(
      new StabilizedCDRIntegrator(&mass, &conv, &diff, &react, &force));

   const int n = fes.GetTrueVSize();
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(RandomVector(n, 1));
   Vector k = RandomVector(n, 2), v = RandomVector(n, 3), Jv, fd;

   GradientAndFD(form, k, v, Jv, fd);
   Jv -= fd;
   return Jv.Norml2()/fd.Norml2();
}

real_t FaceX0(const Vector &p) { return 0.5*sin(3.0*p(0)) + 0.3*cos(2.0*p(1)); }
real_t FaceK(const Vector &p) { return 0.4*cos(2.0*p(0) + p(1)) - 0.2; }
real_t FaceV(const Vector &p) { return sin(p(0) - 2.0*p(1)); }

/// True-dof vector of the projection of @a f.
template <typename GfT, typename FesT>
Vector ProjectedTrueDofs(FesT &fes, real_t (*f)(const Vector &))
{
   FunctionCoefficient coeff(f);
   GfT gf(&fes);
   gf.ProjectCoefficient(coeff);
   Vector tv;
   gf.GetTrueDofs(tv);
   return tv;
}

/** Norms of the residual and of the gradient action, and the relative
    gradient error against finite differences, for a form with domain,
    interior face and boundary face terms. x0, k and v are projections of
    smooth functions, so on DG spaces serial and parallel runs give the same
    norms. */
template <typename FormT, typename GfT, typename FesT, typename NormT>
void FaceTermNorms(FesT &fes, NormT norm, real_t &r_norm, real_t &Jv_norm,
                   real_t &err)
{
   FormT form(&fes);
   form.AddTimeDepDomainIntegrator(new RateNonlinearIntegrator);
   form.AddTimeDepInteriorFaceIntegrator(new FaceRateIntegrator);
   form.AddTimeDepBdrFaceIntegrator(new FaceRateIntegrator);

   const Vector x0 = ProjectedTrueDofs<GfT>(fes, FaceX0);
   const Vector k = ProjectedTrueDofs<GfT>(fes, FaceK);
   const Vector v = ProjectedTrueDofs<GfT>(fes, FaceV);
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(x0);

   Vector Jv, fd, r(k.Size());
   GradientAndFD(form, k, v, Jv, fd);
   form.Mult(k, r);
   r_norm = norm(r);
   Jv_norm = norm(Jv);
   Jv -= fd;
   err = norm(Jv)/norm(fd);
}

/// Block version of FaceTermNorms().
template <typename FormT, typename GfT, typename FesT, typename NormT>
void BlockFaceTermNorms(Array<FesT *> &fes, NormT norm, real_t &r_norm,
                        real_t &Jv_norm, real_t &err)
{
   FormT form(fes);
   form.AddTimeDepDomainIntegrator(new BlockRateNonlinearIntegrator);
   form.AddTimeDepInteriorFaceIntegrator(new BlockFaceRateIntegrator);
   form.AddTimeDepBdrFaceIntegrator(new BlockFaceRateIntegrator);

   const Array<int> &offsets = form.GetBlockTrueOffsets();
   BlockVector x0(offsets), k(offsets), v(offsets);
   x0.GetBlock(0).Set(1.0, ProjectedTrueDofs<GfT>(*fes[0], FaceX0));
   x0.GetBlock(1).Set(1.0, ProjectedTrueDofs<GfT>(*fes[1], FaceK));
   k.GetBlock(0).Set(1.0, ProjectedTrueDofs<GfT>(*fes[0], FaceK));
   k.GetBlock(1).Set(1.0, ProjectedTrueDofs<GfT>(*fes[1], FaceV));
   v.GetBlock(0).Set(1.0, ProjectedTrueDofs<GfT>(*fes[0], FaceV));
   v.GetBlock(1).Set(1.0, ProjectedTrueDofs<GfT>(*fes[1], FaceX0));
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(x0);

   Vector Jv, fd, r(k.Size());
   GradientAndFD(form, k, v, Jv, fd);
   form.Mult(k, r);
   r_norm = norm(r);
   Jv_norm = norm(Jv);
   Jv -= fd;
   err = norm(Jv)/norm(fd);
}

} // namespace timedep_nonlinearform

using namespace timedep_nonlinearform;

TEST_CASE("TimeDepNonlinearForm gradient", "[TimeDepNLForm]")
{
   const real_t tol = 1e-6;

   SECTION("H1, conforming")
   {
      Mesh mesh = Mesh::MakeCartesian2D(4, 4, Element::QUADRILATERAL);
      H1_FECollection fec(2, 2);
      FiniteElementSpace fes(&mesh, &fec);
      REQUIRE(fes.GetProlongationMatrix() == nullptr);
      REQUIRE(SerialGradientError(fes) < tol);
   }

   SECTION("H1, nonconforming (constrained)")
   {
      Mesh mesh = MakeNCMesh(4);
      H1_FECollection fec(2, 2);
      FiniteElementSpace fes(&mesh, &fec);
      REQUIRE(fes.GetProlongationMatrix() != nullptr);
      REQUIRE(SerialGradientError(fes) < tol);
   }

   SECTION("NURBS")
   {
      Mesh mesh = MakeNURBSMesh(2);
      FiniteElementSpace fes(&mesh, mesh.GetNodes()->OwnFEC());
      REQUIRE(SerialGradientError(fes) < tol);
   }
}

TEST_CASE("BlockTimeDepNonlinearForm gradient", "[TimeDepNLForm]")
{
   const real_t tol = 1e-6;

   SECTION("H1, conforming")
   {
      Mesh mesh = Mesh::MakeCartesian2D(4, 4, Element::QUADRILATERAL);
      H1_FECollection fec_u(2, 2), fec_v(1, 2);
      FiniteElementSpace fes_u(&mesh, &fec_u), fes_v(&mesh, &fec_v);
      REQUIRE(SerialBlockGradientError(fes_u, fes_v) < tol);
   }

   SECTION("H1, nonconforming (constrained)")
   {
      Mesh mesh = MakeNCMesh(4);
      H1_FECollection fec_u(2, 2), fec_v(1, 2);
      FiniteElementSpace fes_u(&mesh, &fec_u), fes_v(&mesh, &fec_v);
      REQUIRE(fes_u.GetProlongationMatrix() != nullptr);
      REQUIRE(SerialBlockGradientError(fes_u, fes_v) < tol);
   }

   SECTION("NURBS")
   {
      Mesh mesh = MakeNURBSMesh(2);
      FiniteElementSpace fes(&mesh, mesh.GetNodes()->OwnFEC());
      REQUIRE(SerialBlockGradientError(fes, fes) < tol);
   }
}

TEST_CASE("TimeDepNonlinearForm state/rate convention", "[TimeDepNLForm]")
{
   SECTION("H1, conforming")
   {
      Mesh mesh = Mesh::MakeCartesian2D(4, 4, Element::QUADRILATERAL);
      H1_FECollection fec(2, 2);
      FiniteElementSpace fes(&mesh, &fec);
      SerialConvention(fes);
   }

   SECTION("NURBS")
   {
      Mesh mesh = MakeNURBSMesh(2);
      FiniteElementSpace fes(&mesh, mesh.GetNodes()->OwnFEC());
      SerialConvention(fes);
   }
}

TEST_CASE("TimeDepNonlinearForm attribute markers", "[TimeDepNLForm]")
{
   Mesh mesh = MakeTwoAttributeMesh(4);
   H1_FECollection fec(2, 2);
   FiniteElementSpace fes(&mesh, &fec);
   CheckMarkers<TimeDepNonlinearForm>(fes, [](const Vector &r)
   { return r.Sum(); });
}

TEST_CASE("TimeDepNonlinearForm interior face gradient", "[TimeDepNLForm]")
{
   const real_t tol = 1e-6;
   Mesh mesh = Mesh::MakeCartesian2D(4, 4, Element::QUADRILATERAL);

   SECTION("Scalar")
   {
      L2_FECollection fec(1, 2);
      FiniteElementSpace fes(&mesh, &fec);
      REQUIRE(SerialFaceGradientError(fes) < tol);
   }

   SECTION("Block")
   {
      L2_FECollection fec_u(2, 2), fec_v(1, 2);
      FiniteElementSpace fes_u(&mesh, &fec_u), fes_v(&mesh, &fec_v);
      REQUIRE(SerialBlockFaceGradientError(fes_u, fes_v) < tol);
   }
}

TEST_CASE("TimeDepNonlinearForm boundary faces", "[TimeDepNLForm]")
{
   Mesh mesh = Mesh::MakeCartesian2D(4, 4, Element::QUADRILATERAL);
   H1_FECollection fec(2, 2);
   FiniteElementSpace fes(&mesh, &fec);
   auto sum = [](const Vector &r) { return r.Sum(); };

   SECTION("Residual")
   {
      CheckBdrFaces<TimeDepNonlinearForm>(fes, sum);
   }

   SECTION("Gradient")
   {
      REQUIRE(SerialFaceGradientError(fes, true) < 1e-6);
   }

   SECTION("Block boundary integrator")
   {
      H1_FECollection fec_v(1, 2);
      FiniteElementSpace fes_v(&mesh, &fec_v);
      Array<FiniteElementSpace *> spaces({&fes, &fes_v});
      CheckBlockBdr<BlockTimeDepNonlinearForm>(spaces, sum);
   }
}

TEST_CASE("TimeDepNonlinearForm energy", "[TimeDepNLForm]")
{
   Mesh mesh = Mesh::MakeCartesian2D(4, 4, Element::QUADRILATERAL);
   H1_FECollection fec(2, 2);
   FiniteElementSpace fes(&mesh, &fec);
   CheckEnergy<TimeDepNonlinearForm>(fes);
}

TEST_CASE("StabilizedCDRIntegrator gradient", "[TimeDepNLForm]")
{
   Mesh mesh = Mesh::MakeCartesian2D(4, 4, Element::QUADRILATERAL);
   H1_FECollection fec(2, 2);
   FiniteElementSpace fes(&mesh, &fec);
   REQUIRE(CDRGradientError(fes) < 1e-6);
}

TEST_CASE("BlockTimeDepNonlinearForm energy", "[TimeDepNLForm]")
{
   H1_FECollection fec_u(2, 2), fec_v(1, 2);

   SECTION("H1, conforming")
   {
      Mesh mesh = Mesh::MakeCartesian2D(4, 4, Element::QUADRILATERAL);
      FiniteElementSpace fes_u(&mesh, &fec_u), fes_v(&mesh, &fec_v);
      Array<FiniteElementSpace *> spaces({&fes_u, &fes_v});
      CheckBlockEnergy<BlockTimeDepNonlinearForm>(spaces);
   }

   SECTION("H1, nonconforming (constrained)")
   {
      Mesh mesh = MakeNCMesh(4);
      FiniteElementSpace fes_u(&mesh, &fec_u), fes_v(&mesh, &fec_v);
      Array<FiniteElementSpace *> spaces({&fes_u, &fes_v});
      CheckBlockEnergy<BlockTimeDepNonlinearForm>(spaces);
   }
}

#ifdef MFEM_USE_MPI

namespace timedep_nonlinearform
{

/// Global sum of the entries of a distributed vector.
real_t ParSum(const Vector &r)
{
   real_t loc = r.Sum(), glob;
   MPI_Allreduce(&loc, &glob, 1, MPITypeMap<real_t>::mpi_type, MPI_SUM,
                 MPI_COMM_WORLD);
   return glob;
}

real_t ParNorm(const ParFiniteElementSpace &pfes, const Vector &x)
{
   return std::sqrt(InnerProduct(pfes.GetComm(), x, x));
}

/** Relative error of the gradient action against finite differences. If
    @a local is true, the gradient is the local one from GetLocalGradient(),
    applied as P^T J_loc P. */
real_t ParallelGradientError(ParFiniteElementSpace &pfes, bool local)
{
   ParTimeDepNonlinearForm form(&pfes);
   form.AddTimeDepDomainIntegrator(new RateNonlinearIntegrator);

   const int n = pfes.GetTrueVSize(), seed = 10*Mpi::WorldRank();
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(RandomVector(n, seed + 1));
   Vector k = RandomVector(n, seed + 2), v = RandomVector(n, seed + 3), Jv, fd;

   GradientAndFD(form, k, v, Jv, fd);
   if (local)
   {
      const SparseMatrix &J_loc = form.GetLocalGradient(k);
      const HypreParMatrix &P = *pfes.Dof_TrueDof_Matrix();
      Vector pv(P.Height()), Jpv(P.Height());
      P.Mult(v, pv);
      J_loc.Mult(pv, Jpv);
      P.MultTranspose(Jpv, Jv);
   }
   const real_t fd_norm = ParNorm(pfes, fd);
   Jv -= fd;
   return ParNorm(pfes, Jv)/fd_norm;
}

/// Block version of ParallelGradientError().
real_t ParallelBlockGradientError(ParFiniteElementSpace &pfes_u,
                                  ParFiniteElementSpace &pfes_v, bool local)
{
   Array<ParFiniteElementSpace *> pfes({&pfes_u, &pfes_v});
   ParBlockTimeDepNonlinearForm form(pfes);
   form.AddTimeDepDomainIntegrator(new BlockRateNonlinearIntegrator);

   const int n = form.Width(), seed = 10*Mpi::WorldRank();
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(RandomVector(n, seed + 1));
   Vector k = RandomVector(n, seed + 2), v = RandomVector(n, seed + 3), Jv, fd;

   GradientAndFD(form, k, v, Jv, fd);
   if (local)
   {
      const BlockOperator &J_loc = form.GetLocalGradient(k);
      const Array<int> &loffsets = form.GetBlockOffsets();
      BlockVector bv(v.GetData(), form.GetBlockTrueOffsets());
      BlockVector bJv(Jv.GetData(), form.GetBlockTrueOffsets());
      BlockVector pv(loffsets), Jpv(loffsets);
      for (int s = 0; s < 2; s++)
      {
         pfes[s]->Dof_TrueDof_Matrix()->Mult(bv.GetBlock(s), pv.GetBlock(s));
      }
      J_loc.Mult(pv, Jpv);
      for (int s = 0; s < 2; s++)
      {
         pfes[s]->Dof_TrueDof_Matrix()->MultTranspose(Jpv.GetBlock(s),
                                                      bJv.GetBlock(s));
      }
   }
   const real_t fd_norm = ParNorm(pfes_u, fd);
   Jv -= fd;
   return ParNorm(pfes_u, Jv)/fd_norm;
}

} // namespace timedep_nonlinearform

TEST_CASE("ParTimeDepNonlinearForm gradient", "[TimeDepNLForm][Parallel]")
{
   const real_t tol = 1e-6;

   SECTION("H1")
   {
      Mesh mesh = Mesh::MakeCartesian2D(8, 8, Element::QUADRILATERAL);
      ParMesh pmesh(MPI_COMM_WORLD, mesh);
      mesh.Clear();
      H1_FECollection fec(2, 2);
      ParFiniteElementSpace pfes(&pmesh, &fec);
      REQUIRE(ParallelGradientError(pfes, false) < tol);
      REQUIRE(ParallelGradientError(pfes, true) < tol);
   }

   SECTION("NURBS")
   {
      Mesh mesh = MakeNURBSMesh(3);
      ParMesh pmesh(MPI_COMM_WORLD, mesh);
      mesh.Clear();
      ParFiniteElementSpace pfes(&pmesh, pmesh.GetNodes()->OwnFEC());
      REQUIRE(ParallelGradientError(pfes, false) < tol);
      REQUIRE(ParallelGradientError(pfes, true) < tol);
   }
}

TEST_CASE("ParBlockTimeDepNonlinearForm gradient",
          "[TimeDepNLForm][Parallel]")
{
   const real_t tol = 1e-6;

   Mesh mesh = Mesh::MakeCartesian2D(8, 8, Element::QUADRILATERAL);
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();
   H1_FECollection fec_u(2, 2), fec_v(1, 2);
   ParFiniteElementSpace pfes_u(&pmesh, &fec_u), pfes_v(&pmesh, &fec_v);
   REQUIRE(ParallelBlockGradientError(pfes_u, pfes_v, false) < tol);
   REQUIRE(ParallelBlockGradientError(pfes_u, pfes_v, true) < tol);
}

TEST_CASE("ParTimeDepNonlinearForm state/rate convention",
          "[TimeDepNLForm][Parallel]")
{
   Mesh mesh = Mesh::MakeCartesian2D(8, 8, Element::QUADRILATERAL);
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();
   H1_FECollection fec(2, 2);
   ParFiniteElementSpace pfes(&pmesh, &fec);

   ParTimeDepNonlinearForm form(&pfes);
   ConventionIntegrator *integ = new ConventionIntegrator;
   form.AddTimeDepDomainIntegrator(integ);

   const int n = pfes.GetTrueVSize(), seed = 10*Mpi::WorldRank();
   const Vector x0 = RandomVector(n, seed + 1), k = RandomVector(n, seed + 2);
   form.SetTimeAndStep(0.0, dt);
   form.SetInitialSolution(x0);

   Vector m(n), y(n), ref(n);
   integ->mode = 2;
   form.Mult(k, m);

   integ->mode = 0;
   form.Mult(k, y);
   add(x0, dt, k, ref);
   ref *= m;
   ref -= y;
   REQUIRE(GlobalLpNorm(infinity(), ref.Normlinf(), MPI_COMM_WORLD)
           == MFEM_Approx(0.0));

   integ->mode = 1;
   form.Mult(k, y);
   ref = k;
   ref *= m;
   ref -= y;
   REQUIRE(GlobalLpNorm(infinity(), ref.Normlinf(), MPI_COMM_WORLD)
           == MFEM_Approx(0.0));
}

TEST_CASE("ParTimeDepNonlinearForm attribute markers",
          "[TimeDepNLForm][Parallel]")
{
   Mesh mesh = MakeTwoAttributeMesh(8);
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();
   H1_FECollection fec(2, 2);
   ParFiniteElementSpace pfes(&pmesh, &fec);
   CheckMarkers<ParTimeDepNonlinearForm>(pfes, ParSum);
}

TEST_CASE("ParTimeDepNonlinearForm boundary faces",
          "[TimeDepNLForm][Parallel]")
{
   Mesh mesh = Mesh::MakeCartesian2D(8, 8, Element::QUADRILATERAL);
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();
   H1_FECollection fec(2, 2), fec_v(1, 2);
   ParFiniteElementSpace pfes(&pmesh, &fec), pfes_v(&pmesh, &fec_v);

   CheckBdrFaces<ParTimeDepNonlinearForm>(pfes, ParSum);

   Array<ParFiniteElementSpace *> spaces({&pfes, &pfes_v});
   CheckBlockBdr<ParBlockTimeDepNonlinearForm>(spaces, ParSum);
}

TEST_CASE("ParTimeDepNonlinearForm energy", "[TimeDepNLForm][Parallel]")
{
   Mesh mesh = Mesh::MakeCartesian2D(8, 8, Element::QUADRILATERAL);
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();
   H1_FECollection fec(2, 2);
   ParFiniteElementSpace pfes(&pmesh, &fec);
   CheckEnergy<ParTimeDepNonlinearForm>(pfes);
}

TEST_CASE("ParBlockTimeDepNonlinearForm energy", "[TimeDepNLForm][Parallel]")
{
   Mesh mesh = Mesh::MakeCartesian2D(8, 8, Element::QUADRILATERAL);
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();
   H1_FECollection fec_u(2, 2), fec_v(1, 2);
   ParFiniteElementSpace pfes_u(&pmesh, &fec_u), pfes_v(&pmesh, &fec_v);
   Array<ParFiniteElementSpace *> spaces({&pfes_u, &pfes_v});
   CheckBlockEnergy<ParBlockTimeDepNonlinearForm>(spaces);
}

TEST_CASE("ParTimeDepNonlinearForm shared faces", "[TimeDepNLForm][Parallel]")
{
   const real_t tol = 1e-6;
   Mesh mesh = Mesh::MakeCartesian2D(6, 6, Element::QUADRILATERAL);
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   auto ser_norm = [](const Vector &x) { return x.Norml2(); };
   auto par_norm = [](const Vector &x)
   { return std::sqrt(InnerProduct(MPI_COMM_WORLD, x, x)); };
   real_t r_s, Jv_s, err_s, r_p, Jv_p, err_p;

   SECTION("Scalar")
   {
      L2_FECollection fec(1, 2);
      FiniteElementSpace fes(&mesh, &fec);
      ParFiniteElementSpace pfes(&pmesh, &fec);
      FaceTermNorms<TimeDepNonlinearForm, GridFunction>(
         fes, ser_norm, r_s, Jv_s, err_s);
      FaceTermNorms<ParTimeDepNonlinearForm, ParGridFunction>(
         pfes, par_norm, r_p, Jv_p, err_p);
   }

   SECTION("Scalar, H1")
   {
      H1_FECollection fec(1, 2);
      FiniteElementSpace fes(&mesh, &fec);
      ParFiniteElementSpace pfes(&pmesh, &fec);
      FaceTermNorms<TimeDepNonlinearForm, GridFunction>(
         fes, ser_norm, r_s, Jv_s, err_s);
      FaceTermNorms<ParTimeDepNonlinearForm, ParGridFunction>(
         pfes, par_norm, r_p, Jv_p, err_p);
   }

   SECTION("Block")
   {
      L2_FECollection fec_u(2, 2), fec_v(1, 2);
      FiniteElementSpace fes_u(&mesh, &fec_u), fes_v(&mesh, &fec_v);
      ParFiniteElementSpace pfes_u(&pmesh, &fec_u), pfes_v(&pmesh, &fec_v);
      Array<FiniteElementSpace *> spaces({&fes_u, &fes_v});
      Array<ParFiniteElementSpace *> pspaces({&pfes_u, &pfes_v});
      BlockFaceTermNorms<BlockTimeDepNonlinearForm, GridFunction>(
         spaces, ser_norm, r_s, Jv_s, err_s);
      BlockFaceTermNorms<ParBlockTimeDepNonlinearForm, ParGridFunction>(
         pspaces, par_norm, r_p, Jv_p, err_p);
   }

   REQUIRE(err_s < tol);
   REQUIRE(r_p == MFEM_Approx(r_s, 1e-10, 1e-10));
   REQUIRE(Jv_p == MFEM_Approx(Jv_s, 1e-10, 1e-10));
   REQUIRE(err_p < tol);
}

#endif // MFEM_USE_MPI
