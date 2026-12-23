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

#include "integrator.hpp"

namespace mfem
{
namespace cahnhilliard
{

const IntegrationRule &GaussRule(Geometry::Type geom, int nq)
{
   // IntRules gives Gauss-Legendre on tensor elements; nq points are exact
   // up to order 2 nq - 1.
   return IntRules.Get(geom, 2*nq - 1);
}

CahnHilliardIntegrator::CahnHilliardIntegrator(real_t alpha, real_t theta,
                                               int dim, int nq_)
   : nq(nq_)
{
   MFEM_VERIFY(dim >= 1 && dim <= CH_MAX_DIM, "invalid dimension");
   par.t = 0.0;
   par.dt = 0.0;
   par.alpha = alpha;
   par.theta = theta;
   par.dim = dim;
   par.pad = 0;
   in.SetSize(CH_NIN);
   out.SetSize(CH_NOUT);
   T.SetSize(CH_NOUT, CH_NIN);
}

const IntegrationRule &
CahnHilliardIntegrator::GetRule(const FiniteElement &el,
                                ElementTransformation &Tr) const
{
   if (IntRule) { return *IntRule; }
   const int n = (nq > 0) ? nq : el.GetOrder() + 1;
   return GaussRule(el.GetGeomType(), n);
}

void CahnHilliardIntegrator::EvalPoint(const FiniteElement &el,
                                       ElementTransformation &Tr,
                                       const Vector &elfun,
                                       const Vector &elrate)
{
   const int nd = el.GetDof(), dim = par.dim;
   el.CalcPhysShape(Tr, shape);
   el.CalcPhysDShape(Tr, dshape);
   el.CalcPhysLaplacian(Tr, lap);

   // B: rows are the input slots (value, gradient, Laplacian) of each shape
   // function; the rate slot is filled in AssembleElementGrad.
   B.SetSize(CH_NIN, nd);
   B = 0.0;
   for (int a = 0; a < nd; a++)
   {
      B(CH_IN_C, a) = shape(a);
      for (int i = 0; i < dim; i++) { B(CH_IN_G + i, a) = dshape(a, i); }
      B(CH_IN_L, a) = lap(a);
   }
   B.Mult(elfun, in);
   in(CH_IN_T) = shape*elrate;
}

void CahnHilliardIntegrator::AssembleElementVector(const FiniteElement &el,
                                                   ElementTransformation &Tr,
                                                   const Vector &elfun,
                                                   const Vector &elrate,
                                                   Vector &elvect)
{
   const int nd = el.GetDof();
   shape.SetSize(nd);
   lap.SetSize(nd);
   dshape.SetSize(nd, par.dim);
   elvect.SetSize(nd);
   elvect = 0.0;
   par.dt = dt;

   const IntegrationRule &ir = GetRule(el, Tr);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      EvalPoint(el, Tr, elfun, elrate);
      ch_residual(&par, in.GetData(), out.GetData());
      // Test functions: B^T out, with the rate slot of B replaced by the value
      // slot (the coefficient of w is out[CH_OUT_V]).
      const real_t w = ip.weight*Tr.Weight();
      for (int a = 0; a < nd; a++)
      {
         real_t r = shape(a)*out(CH_OUT_V) + lap(a)*out(CH_OUT_L);
         for (int i = 0; i < par.dim; i++) { r += dshape(a, i)*out(CH_OUT_G + i); }
         elvect(a) += w*r;
      }
   }
}

void CahnHilliardIntegrator::AssembleElementGrad(const FiniteElement &el,
                                                 ElementTransformation &Tr,
                                                 const Vector &elfun,
                                                 const Vector &elrate,
                                                 DenseMatrix &elmat)
{
   const int nd = el.GetDof();
   shape.SetSize(nd);
   lap.SetSize(nd);
   dshape.SetSize(nd, par.dim);
   elmat.SetSize(nd);
   elmat = 0.0;
   par.dt = dt;

   DenseMatrix Bk(CH_NIN, nd), Bout(CH_NOUT, nd);
   const IntegrationRule &ir = GetRule(el, Tr);
   for (int q = 0; q < ir.GetNPoints(); q++)
   {
      const IntegrationPoint &ip = ir.IntPoint(q);
      Tr.SetIntPoint(&ip);
      EvalPoint(el, Tr, elfun, elrate);
      ch_tangent(&par, in.GetData(), T.GetData());
      // T is stored row-major in the header, DenseMatrix is column-major.
      DenseMatrix Tm(CH_NOUT, CH_NIN);
      for (int o = 0; o < CH_NOUT; o++)
         for (int i = 0; i < CH_NIN; i++)
         {
            Tm(o, i) = T.GetData()[o*CH_NIN + i];
         }

      // Derivative of the inputs w.r.t. the rate dofs: dt * (value, grad,
      // lap) for the state slots and the value for the rate slot.
      const real_t w = ip.weight*Tr.Weight();
      for (int a = 0; a < nd; a++)
      {
         for (int i = 0; i < CH_NIN - 1; i++) { Bk(i, a) = dt*B(i, a); }
         Bk(CH_IN_T, a) = shape(a);
      }
      // Test-function matrix (CH_NOUT x nd), scaled by the weight.
      Bout = 0.0;
      for (int a = 0; a < nd; a++)
      {
         Bout(CH_OUT_V, a) = w*shape(a);
         for (int i = 0; i < par.dim; i++) { Bout(CH_OUT_G + i, a) = w*dshape(a, i); }
         Bout(CH_OUT_L, a) = w*lap(a);
      }
      TB.SetSize(CH_NOUT, nd);
      Mult(Tm, Bk, TB);
      AddMultAtB(Bout, TB, elmat);
   }
}

} // namespace cahnhilliard
} // namespace mfem
