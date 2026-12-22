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
#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <vector>

using namespace mfem;

namespace intrules_cut
{

using Region = CutIntegrationRules::Region;

#ifdef MFEM_USE_SINGLE
constexpr real_t tol = 1e-4;
#else
constexpr real_t tol = 1e-11;
#endif

/// Level set sign*(s - c), where s is the sum of the reference coordinates
/// selected by the bits of mask. It is linear in reference coordinates.
class RefLevelSet : public Coefficient
{
   const int mask;
   const real_t c, sign;
public:
   RefLevelSet(int mask_, real_t c_, real_t sign_ = 1.0)
      : mask(mask_), c(c_), sign(sign_) { }

   real_t Eval(ElementTransformation &, const IntegrationPoint &ip) override
   {
      real_t s = 0.0;
      if (mask & 1) { s += ip.x; }
      if (mask & 2) { s += ip.y; }
      if (mask & 4) { s += ip.z; }
      return sign * (s - c);
   }
};

/// Level set g.xi - c, linear in reference coordinates xi.
class RefLinearLevelSet : public Coefficient
{
   const real_t g[3], c;
public:
   RefLinearLevelSet(real_t g0, real_t g1, real_t g2, real_t c_)
      : g{g0, g1, g2}, c(c_) { }

   real_t Eval(ElementTransformation &, const IntegrationPoint &ip) override
   { return g[0]*ip.x + g[1]*ip.y + g[2]*ip.z - c; }
};

/// Level set that is quadratic in reference coordinates.
class RefQuadraticLevelSet : public Coefficient
{
public:
   real_t Eval(ElementTransformation &, const IntegrationPoint &ip) override
   { return (ip.x - 0.3)*(ip.x - 0.3) - 0.01; }
};

real_t Factorial(int n)
{
   real_t f = 1.0;
   for (int i = 2; i <= n; i++) { f *= i; }
   return f;
}

/// Integral of s^p (1-s)^q over [c,1].
real_t BetaTail(int p, int q, real_t c)
{
   const IntegrationRule &ir = IntRules.Get(Geometry::SEGMENT, p + q);
   real_t sum = 0.0;
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      const IntegrationPoint &ip = ir.IntPoint(i);
      const real_t s = c + (1.0 - c) * ip.x;
      sum += ip.weight * std::pow(s, p) * std::pow(1.0 - s, q);
   }
   return (1.0 - c) * sum;
}

/** Exact integrals of the monomial xi^alpha over the reference simplex of
    dimension dim: over the whole simplex (full), over its part where s >= c
    (upper), and over the plane s = c (cut), where s is the sum of the
    coordinates selected by the bits of mask. With k selected coordinates, the
    integrals over the planes s = const of the selected and the other
    coordinates are Dirichlet integrals. */
void ExactIntegrals(int dim, int mask, real_t c, const int alpha[3],
                    real_t &full, real_t &upper, real_t &cut)
{
   int k = 0, a_sel = 0, a_oth = 0;
   real_t prod = 1.0;
   for (int d = 0; d < dim; d++)
   {
      prod *= Factorial(alpha[d]);
      if ((mask >> d) & 1) { k++; a_sel += alpha[d]; }
      else { a_oth += alpha[d]; }
   }
   const int p = a_sel + k - 1, q = a_oth + dim - k;
   const real_t C = prod / (Factorial(p) * Factorial(q));
   full = prod / Factorial(a_sel + a_oth + dim);
   if (c > 1.0) { upper = cut = 0.0; return; }
   upper = C * BetaTail(p, q, c);
   cut = std::sqrt(real_t(k)) * C * std::pow(c, p) * std::pow(1.0 - c, q);
}

real_t Monomial(const IntegrationPoint &ip, const int alpha[3])
{
   return std::pow(ip.x, alpha[0]) * std::pow(ip.y, alpha[1]) *
          std::pow(ip.z, alpha[2]);
}

/// Physical weights of a volume rule (sw == nullptr) or of a surface rule
/// with the surface weights @a sw.
Vector PhysWeights(ElementTransformation &Tr, const IntegrationRule &ir,
                   const Vector *sw = nullptr)
{
   Vector w(ir.GetNPoints());
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      Tr.SetIntPoint(&ir.IntPoint(i));
      w(i) = ir.IntPoint(i).weight * Tr.Weight() * (sw ? (*sw)(i) : 1.0);
   }
   return w;
}

real_t Integrate(const IntegrationRule &ir, const Vector &w,
                 const int alpha[3])
{
   real_t sum = 0.0;
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      sum += w(i) * Monomial(ir.IntPoint(i), alpha);
   }
   return sum;
}

/// Mesh with one simplex: the reference element, or a general one.
Mesh SimplexMesh(int dim, bool mapped)
{
   const real_t ref[4][3] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
   const real_t gen[4][3] = {{0.1, 0.2, 0.3}, {1.2, 0.1, 0.4},
      {0.3, 1.4, 0.2}, {0.2, 0.3, 1.1}
   };
   const real_t (*v)[3] = mapped ? gen : ref;
   Mesh mesh(dim, dim + 1, 1);
   for (int i = 0; i <= dim; i++) { mesh.AddVertex(v[i]); }
   const int vi[4] = {0, 1, 2, 3};
   if (dim == 1) { mesh.AddSegment(vi); }
   else if (dim == 2) { mesh.AddTriangle(vi); }
   else { mesh.AddTet(vi); }
   mesh.FinalizeMesh(0, false);
   return mesh;
}

/// All monomial exponents of total degree up to order in dim dimensions.
std::vector<std::array<int,3>> Exponents(int dim, int order)
{
   std::vector<std::array<int,3>> alphas;
   for (int a = 0; a <= order; a++)
   {
      for (int b = 0; b <= (dim > 1 ? order - a : 0); b++)
      {
         for (int e = 0; e <= (dim > 2 ? order - a - b : 0); e++)
         {
            alphas.push_back({a, b, e});
         }
      }
   }
   return alphas;
}

/// Physical cut measure per reference cut measure for an affine element:
/// the area ratio of the plane with normal g (reference coordinates),
/// computed from the images of tangents to the plane.
real_t AffineCutRatio(ElementTransformation &Tr, int dim, const real_t g[3])
{
   if (dim == 1) { return 1.0; } // the cut is a point
   const DenseMatrix &J = Tr.Jacobian();
   if (dim == 2)
   {
      Vector t(2), Jt(2);
      t(0) = -g[1]; t(1) = g[0];
      J.Mult(t, Jt);
      return Jt.Norml2() / t.Norml2();
   }
   // Two tangents to the plane: t1 = g x e, t2 = g x t1
   Vector gv(3), e(3), t1(3), t2(3), Jt1(3), Jt2(3), n(3), Jn(3);
   gv(0) = g[0]; gv(1) = g[1]; gv(2) = g[2];
   e = 0.0;
   e(std::abs(g[0]) < 0.5 ? 0 : 1) = 1.0;
   gv.cross3D(e, t1);
   gv.cross3D(t1, t2);
   J.Mult(t1, Jt1);
   J.Mult(t2, Jt2);
   t1.cross3D(t2, n);
   Jt1.cross3D(Jt2, Jn);
   return Jn.Norml2() / n.Norml2();
}

} // namespace intrules_cut

using namespace intrules_cut;

TEST_CASE("LinearCutIntRules exactness",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]")
{
   const int dim = GENERATE(1, 2, 3);
   const bool mapped = GENERATE(false, true);
   const int order = GENERATE(1, 2, 3, 5);
   CAPTURE(dim, mapped, order);

   Mesh mesh = SimplexMesh(dim, mapped);
   IsoparametricTransformation Tr;
   mesh.GetElementTransformation(0, &Tr);
   Tr.SetIntPoint(&Geometries.GetCenter(Tr.GetGeometryType()));
   const real_t detJ = std::abs(Tr.Weight());
   if (!mapped) { REQUIRE(detJ == MFEM_Approx(1.0)); }

   const auto alphas = Exponents(dim, order);
   // Cuts through the interior, through or very close to a vertex, edge or
   // face, and no cut.
   const real_t cs[] = {0.3, 0.71, 0.0, 1.0, 1e-9, 1.0 - 1e-9, 1.5};
   for (int mask = 1; mask < (1 << dim); mask++)
   {
      for (const real_t c : cs)
      {
         for (const real_t sign : {1.0, -1.0})
         {
            CAPTURE(mask, c, sign);
            RefLevelSet ls(mask, c, sign);
            LinearCutIntRules cut_rules(order, ls);
            IntegrationRule ir_pos, ir_neg, ir_both, ir_cut;
            cut_rules.GetVolumeIntegrationRule(Tr, ir_pos);
            cut_rules.SetRegion(Region::NEGATIVE);
            REQUIRE(cut_rules.GetRegion() == Region::NEGATIVE);
            cut_rules.GetVolumeIntegrationRule(Tr, ir_neg);
            cut_rules.SetRegion(Region::BOTH);
            cut_rules.GetVolumeIntegrationRule(Tr, ir_both);
            cut_rules.GetSurfaceIntegrationRule(Tr, ir_cut);
            Vector sw;
            cut_rules.GetSurfaceWeights(Tr, ir_cut, sw);

            REQUIRE(ir_both.GetNPoints() ==
                    ir_pos.GetNPoints() + ir_neg.GetNPoints());
            const Vector w_pos = PhysWeights(Tr, ir_pos);
            const Vector w_neg = PhysWeights(Tr, ir_neg);
            const Vector w_both = PhysWeights(Tr, ir_both);
            const Vector w_cut = PhysWeights(Tr, ir_cut, &sw);

            // The zero level set is reported as a cut only if a vertex is
            // negative (a vertex value of zero counts as positive).
            bool has_neg_vertex = false;
            const IntegrationRule &verts =
               *Geometries.GetVertices(Tr.GetGeometryType());
            for (int i = 0; i < verts.GetNPoints(); i++)
            {
               if (ls.Eval(Tr, verts.IntPoint(i)) < 0.0)
               {
                  has_neg_vertex = true;
               }
            }
            const real_t g[3] = {real_t(mask & 1), real_t((mask >> 1) & 1),
                                 real_t((mask >> 2) & 1)
                                };
            const real_t cut_ratio = AffineCutRatio(Tr, dim, g);

            for (const auto &alpha : alphas)
            {
               CAPTURE(alpha[0], alpha[1], alpha[2]);
               real_t full, upper, cut;
               ExactIntegrals(dim, mask, c, alpha.data(), full, upper, cut);
               const real_t pos = (sign > 0) ? upper : full - upper;
               const real_t neg = full - pos;
               if (!has_neg_vertex) { cut = 0.0; }

               const real_t I_pos = Integrate(ir_pos, w_pos, alpha.data());
               const real_t I_neg = Integrate(ir_neg, w_neg, alpha.data());
               const real_t I_both = Integrate(ir_both, w_both, alpha.data());
               const real_t I_cut = Integrate(ir_cut, w_cut, alpha.data());
               REQUIRE(I_pos == MFEM_Approx(detJ * pos, tol, tol));
               REQUIRE(I_neg == MFEM_Approx(detJ * neg, tol, tol));
               REQUIRE(I_both == MFEM_Approx(detJ * full, tol, tol));
               REQUIRE(I_pos + I_neg == MFEM_Approx(I_both, tol, tol));
               REQUIRE(I_cut == MFEM_Approx(cut_ratio * cut, tol, tol));
            }
         }
      }
   }
}

TEST_CASE("LinearCutIntRules general cuts",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]")
{
   const int dim = GENERATE(2, 3);
   CAPTURE(dim);
   Mesh mesh = SimplexMesh(dim, false);
   IsoparametricTransformation Tr;
   mesh.GetElementTransformation(0, &Tr);
   const Geometry::Type geom = Tr.GetGeometryType();
   const int order = dim + 1;

   // Level sets g.xi - c with all sign patterns of the vertices
   const real_t gs[][4] = {{0.7, -1.3, 0.4, 0.1}, {-0.9, 0.8, 1.1, 0.2},
      {1.2, 0.9, -0.6, 0.5}, {0.4, 0.5, 0.6, 0.3}, {-1.0, -0.4, 0.7, -0.35},
      {1.0, -1.0, 1.0, 0.0}, {0.3, 0.3, -0.8, -0.1}
   };
   for (const auto &g : gs)
   {
      CAPTURE(g[0], g[1], g[2], g[3]);
      RefLinearLevelSet ls(g[0], g[1], dim == 3 ? g[2] : 0.0, g[3]);
      LinearCutIntRules cut_rules(order, ls, Region::POSITIVE);
      IntegrationRule ir_pos, ir_neg, ir_both, ir_cut;
      cut_rules.GetVolumeIntegrationRule(Tr, ir_pos);
      cut_rules.SetRegion(Region::NEGATIVE);
      cut_rules.GetVolumeIntegrationRule(Tr, ir_neg);
      cut_rules.SetRegion(Region::BOTH);
      cut_rules.GetVolumeIntegrationRule(Tr, ir_both);
      cut_rules.GetSurfaceIntegrationRule(Tr, ir_cut);

      // Positive + negative parts integrate polynomials like the full rule
      const IntegrationRule &ir_full = IntRules.Get(geom, order);
      for (const auto &alpha : Exponents(dim, order))
      {
         Vector w_pos(ir_pos.GetNPoints()), w_neg(ir_neg.GetNPoints()),
                w_full(ir_full.GetNPoints());
         for (int i = 0; i < w_pos.Size(); i++)
         { w_pos(i) = ir_pos.IntPoint(i).weight; }
         for (int i = 0; i < w_neg.Size(); i++)
         { w_neg(i) = ir_neg.IntPoint(i).weight; }
         for (int i = 0; i < w_full.Size(); i++)
         { w_full(i) = ir_full.IntPoint(i).weight; }
         REQUIRE(Integrate(ir_pos, w_pos, alpha.data()) +
                 Integrate(ir_neg, w_neg, alpha.data()) ==
                 MFEM_Approx(Integrate(ir_full, w_full, alpha.data()),
                             tol, tol));
      }

      // The BOTH rule integrates exactly a function that is a different
      // polynomial on each side of the cut.
      auto f_pos = [](const IntegrationPoint &ip)
      { return 1.0 + ip.x*ip.y - 2.0*ip.z*ip.z; };
      auto f_neg = [](const IntegrationPoint &ip)
      { return -3.0 + ip.x*ip.x + ip.y*ip.z + ip.z; };
      real_t I_both = 0.0, I_sides = 0.0;
      for (int i = 0; i < ir_both.GetNPoints(); i++)
      {
         const IntegrationPoint &ip = ir_both.IntPoint(i);
         I_both += ip.weight * (ls.Eval(Tr, ip) >= 0.0 ? f_pos(ip) : f_neg(ip));
      }
      for (int i = 0; i < ir_pos.GetNPoints(); i++)
      {
         I_sides += ir_pos.IntPoint(i).weight * f_pos(ir_pos.IntPoint(i));
      }
      for (int i = 0; i < ir_neg.GetNPoints(); i++)
      {
         I_sides += ir_neg.IntPoint(i).weight * f_neg(ir_neg.IntPoint(i));
      }
      REQUIRE(I_both == MFEM_Approx(I_sides, tol, tol));

      // Divergence theorem on each side, for F = b v, with b the bubble
      // function (zero on the element boundary) and v a constant vector:
      // int_pos div F = -int_cut F.grad(ls)/|grad(ls)| = -int_neg div F.
      const real_t v[3] = {0.3, -0.7, 0.5};
      const real_t gn = std::sqrt(g[0]*g[0] + g[1]*g[1] +
                                  (dim == 3 ? g[2]*g[2] : 0.0));
      auto bubble = [dim](const IntegrationPoint &ip, real_t *grad)
      {
         const real_t l[4] = {1.0 - ip.x - ip.y - (dim == 3 ? ip.z : 0.0),
                              ip.x, ip.y, ip.z
                             };
         real_t b = 1.0;
         for (int i = 0; i <= dim; i++) { b *= l[i]; }
         // d(l_i)/dx_d = delta_{i,d+1} - delta_{i,0}
         for (int d = 0; d < dim; d++)
         {
            real_t p0 = 1.0, pd = 1.0;
            for (int i = 0; i <= dim; i++)
            {
               if (i != 0) { p0 *= l[i]; }
               if (i != d + 1) { pd *= l[i]; }
            }
            grad[d] = pd - p0;
         }
         return b;
      };
      real_t div_pos = 0.0, div_neg = 0.0, flux = 0.0, grad[3];
      for (int i = 0; i < ir_pos.GetNPoints(); i++)
      {
         bubble(ir_pos.IntPoint(i), grad);
         for (int d = 0; d < dim; d++)
         {
            div_pos += ir_pos.IntPoint(i).weight * grad[d] * v[d];
         }
      }
      for (int i = 0; i < ir_neg.GetNPoints(); i++)
      {
         bubble(ir_neg.IntPoint(i), grad);
         for (int d = 0; d < dim; d++)
         {
            div_neg += ir_neg.IntPoint(i).weight * grad[d] * v[d];
         }
      }
      for (int i = 0; i < ir_cut.GetNPoints(); i++)
      {
         const real_t b = bubble(ir_cut.IntPoint(i), grad);
         for (int d = 0; d < dim; d++)
         {
            flux += ir_cut.IntPoint(i).weight * b * v[d] * g[d] / gn;
         }
      }
      REQUIRE(div_pos == MFEM_Approx(-flux, tol, tol));
      REQUIRE(div_neg == MFEM_Approx(flux, tol, tol));
   }
}

TEST_CASE("LinearCutIntRules curved element",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]")
{
   const int dim = GENERATE(2, 3);
   CAPTURE(dim);
   Mesh mesh = SimplexMesh(dim, false);
   mesh.SetCurvature(2);
   mesh.Transform([](const Vector &x, Vector &y)
   {
      y = x;
      y(0) += 0.1 * x(1) * x(1);
      y(1) += 0.1 * x(0) * x(0);
      if (x.Size() == 3) { y(2) += 0.1 * x(0) * x(1); y(0) += 0.05 * x(2); }
   });
   IsoparametricTransformation Tr;
   mesh.GetElementTransformation(0, &Tr);
   const Geometry::Type geom = Tr.GetGeometryType();

   // Level set xi_0 - c: the positive part is {xi_0 >= c}, a simplex
   const real_t c = 0.4;
   RefLevelSet ls(1, c);
   const int order = 16;
   LinearCutIntRules cut_rules(order, ls);
   IntegrationRule ir_pos, ir_neg, ir_cut;
   cut_rules.GetVolumeIntegrationRule(Tr, ir_pos);
   cut_rules.SetRegion(Region::NEGATIVE);
   cut_rules.GetVolumeIntegrationRule(Tr, ir_neg);
   cut_rules.GetSurfaceIntegrationRule(Tr, ir_cut);
   Vector sw;
   cut_rules.GetSurfaceWeights(Tr, ir_cut, sw);
   const real_t vol_pos = PhysWeights(Tr, ir_pos).Sum();
   const real_t vol_neg = PhysWeights(Tr, ir_neg).Sum();
   const real_t cut_meas = PhysWeights(Tr, ir_cut, &sw).Sum();
   const real_t vol = PhysWeights(Tr, IntRules.Get(geom, order)).Sum();

   // Reference values with iterated 1D Gauss rules on {xi_0 >= c} and on the
   // cut {xi_0 = c}: the volume integrand det(J) is a polynomial, and the cut
   // integrand |J t| (2D) or |J t1 x J t2| (3D) is smooth.
   const IntegrationRule &ir1 = IntRules.Get(Geometry::SEGMENT, order);
   real_t vol_ex = 0.0, cut_ex = 0.0;
   IntegrationPoint ip;
   ip.Init(0);
   for (int i = 0; i < ir1.GetNPoints(); i++)
   {
      const real_t x = c + (1.0 - c) * ir1.IntPoint(i).x;
      const real_t wx = (1.0 - c) * ir1.IntPoint(i).weight;
      for (int j = 0; j < ir1.GetNPoints(); j++)
      {
         const real_t y = (1.0 - x) * ir1.IntPoint(j).x;
         const real_t wy = (1.0 - x) * ir1.IntPoint(j).weight;
         const real_t ycut = (1.0 - c) * ir1.IntPoint(j).x;
         const real_t wycut = (1.0 - c) * ir1.IntPoint(j).weight;
         if (dim == 2)
         {
            ip.Set2(x, y);
            Tr.SetIntPoint(&ip);
            vol_ex += wx * wy * Tr.Weight();
            if (i == 0)
            {
               ip.Set2(c, ycut);
               Tr.SetIntPoint(&ip);
               const DenseMatrix &J = Tr.Jacobian();
               cut_ex += wycut * std::hypot(J(0, 1), J(1, 1));
            }
            continue;
         }
         for (int k = 0; k < ir1.GetNPoints(); k++)
         {
            const real_t z = (1.0 - x - y) * ir1.IntPoint(k).x;
            const real_t wz = (1.0 - x - y) * ir1.IntPoint(k).weight;
            ip.Set3(x, y, z);
            Tr.SetIntPoint(&ip);
            vol_ex += wx * wy * wz * Tr.Weight();
            if (i == 0)
            {
               const real_t zcut = (1.0 - c - ycut) * ir1.IntPoint(k).x;
               const real_t wzcut = (1.0 - c - ycut) * ir1.IntPoint(k).weight;
               ip.Set3(c, ycut, zcut);
               Tr.SetIntPoint(&ip);
               const DenseMatrix &J = Tr.Jacobian();
               Vector t1(3), t2(3), n(3);
               J.GetColumn(1, t1);
               J.GetColumn(2, t2);
               t1.cross3D(t2, n);
               cut_ex += wycut * wzcut * n.Norml2();
            }
         }
      }
   }
   REQUIRE(vol_pos == MFEM_Approx(vol_ex, tol, tol));
   REQUIRE(vol_pos + vol_neg == MFEM_Approx(vol, tol, tol));
#ifdef MFEM_USE_SINGLE
   REQUIRE(cut_meas == MFEM_Approx(cut_ex, tol, tol));
#else
   REQUIRE(cut_meas == MFEM_Approx(cut_ex, 1e-9, 1e-9));
#endif
}

namespace intrules_cut
{

/// Sums over the local elements of a mesh: the volumes of the positive and
/// negative parts and of the elements, and the measure of the cut.
void CutSums(Mesh &mesh, Coefficient &ls, int order, real_t sums[4])
{
   LinearCutIntRules cut_rules(order, ls);
   for (int i = 0; i < 4; i++) { sums[i] = 0.0; }
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      ElementTransformation &Tr = *mesh.GetElementTransformation(e);
      IntegrationRule ir_pos, ir_neg, ir_cut;
      cut_rules.SetRegion(Region::POSITIVE);
      cut_rules.GetVolumeIntegrationRule(Tr, ir_pos);
      cut_rules.SetRegion(Region::NEGATIVE);
      cut_rules.GetVolumeIntegrationRule(Tr, ir_neg);
      cut_rules.GetSurfaceIntegrationRule(Tr, ir_cut);
      Vector sw;
      cut_rules.GetSurfaceWeights(Tr, ir_cut, sw);
      sums[0] += PhysWeights(Tr, ir_pos).Sum();
      sums[1] += PhysWeights(Tr, ir_neg).Sum();
      sums[2] += PhysWeights(Tr, IntRules.Get(Tr.GetGeometryType(),
                                              order)).Sum();
      sums[3] += PhysWeights(Tr, ir_cut, &sw).Sum();
   }
}

/// Unit segment, square or cube meshed with simplices (or with squares and
/// cubes if @a split), a plane level set, and the exact positive volume and
/// cut measure. With @a along_faces, the plane x = 0.4 contains mesh vertices,
/// edges and faces, and each part of the cut must be counted once.
Mesh PlaneCutMesh(int dim, bool along_faces, bool split,
                  std::function<real_t(const Vector &)> &ls_func,
                  real_t &pos_ex, real_t &cut_ex)
{
   const Element::Type type2 = split ? Element::QUADRILATERAL :
                               Element::TRIANGLE;
   const Element::Type type3 = split ? Element::HEXAHEDRON :
                               Element::TETRAHEDRON;
   if (along_faces)
   {
      ls_func = [](const Vector &x) { return x(0) - 0.4; };
      pos_ex = 0.6;
      cut_ex = 1.0;
      return (dim == 1) ? Mesh::MakeCartesian1D(5) :
             (dim == 2) ? Mesh::MakeCartesian2D(5, 5, type2) :
             Mesh::MakeCartesian3D(5, 5, 5, type3);
   }
   if (dim == 1)
   {
      ls_func = [](const Vector &x) { return x(0) - 0.37; };
      pos_ex = 0.63;
      cut_ex = 1.0;
      return Mesh::MakeCartesian1D(5);
   }
   if (dim == 2)
   {
      // The line passes through the vertex (0.6, 0)
      ls_func = [](const Vector &x) { return x(0) + 0.5*x(1) - 0.6; };
      pos_ex = 0.65;
      cut_ex = std::sqrt(1.25);
      return Mesh::MakeCartesian2D(5, 5, type2);
   }
   ls_func = [](const Vector &x)
   { return x(0) + 0.5*x(1) + 0.25*x(2) - 0.8; };
   pos_ex = 0.575;
   cut_ex = std::sqrt(1.3125);
   return Mesh::MakeCartesian3D(3, 3, 3, type3);
}

/// Mesh with one segment, square or cube: the reference element, or an
/// affine image of it.
Mesh SplitGeomMesh(int dim, bool mapped)
{
   Mesh mesh = (dim == 1) ? Mesh::MakeCartesian1D(1) :
               (dim == 2) ?
               Mesh::MakeCartesian2D(1, 1, Element::QUADRILATERAL) :
               Mesh::MakeCartesian3D(1, 1, 1, Element::HEXAHEDRON);
   if (mapped)
   {
      mesh.Transform([](const Vector &x, Vector &y)
      {
         const real_t A[3][3] = {{1.2, 0.3, -0.2}, {0.0, 0.9, 0.4},
            {0.1, -0.3, 1.1}
         };
         y.SetSize(x.Size());
         for (int i = 0; i < x.Size(); i++)
         {
            y(i) = 0.1 * (i + 1);
            for (int j = 0; j < x.Size(); j++) { y(i) += A[i][j] * x(j); }
         }
      });
   }
   return mesh;
}

/// The split collection of dimension @a dim, reduced or not.
std::unique_ptr<FiniteElementCollection> SplitFEC(int dim, bool reduced)
{
   if (reduced)
   {
      return std::unique_ptr<FiniteElementCollection>(
                new H1SplitReduced_FECollection);
   }
   return std::unique_ptr<FiniteElementCollection>(
             new H1Split_FECollection(dim));
}

} // namespace intrules_cut

TEST_CASE("LinearCutIntRules mesh conservation",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]")
{
   const int dim = GENERATE(1, 2, 3);
   const int order = GENERATE(1, 3);
   CAPTURE(dim, order);

   SECTION("Affine mesh, plane level set")
   {
      const bool along_faces = GENERATE(false, true);
      CAPTURE(along_faces);
      std::function<real_t(const Vector &)> ls_func;
      real_t pos_ex, cut_ex;
      Mesh mesh = PlaneCutMesh(dim, along_faces, false, ls_func, pos_ex,
                               cut_ex);
      FunctionCoefficient ls(ls_func);
      real_t sums[4];
      CutSums(mesh, ls, order, sums);
      REQUIRE(sums[2] == MFEM_Approx(1.0, tol, tol));
      REQUIRE(sums[0] + sums[1] == MFEM_Approx(sums[2], tol, tol));
      REQUIRE(sums[0] == MFEM_Approx(pos_ex, tol, tol));
      REQUIRE(sums[3] == MFEM_Approx(cut_ex, tol, tol));
   }

   SECTION("Curved mesh, P1 level set")
   {
      if (dim == 1) { return; }
      Mesh mesh = (dim == 2) ?
                  Mesh::MakeCartesian2D(4, 4, Element::TRIANGLE) :
                  Mesh::MakeCartesian3D(2, 2, 2, Element::TETRAHEDRON);
      mesh.SetCurvature(3);
      mesh.Transform([](const Vector &x, Vector &y)
      {
         y = x;
         for (int d = 0; d < x.Size(); d++)
         {
            y(d) += 0.05 * std::sin(M_PI * x((d + 1) % x.Size()));
         }
      });
      H1_FECollection fec(1, dim);
      FiniteElementSpace fes(&mesh, &fec);
      GridFunction ls_gf(&fes);
      FunctionCoefficient ls_func([](const Vector &x)
      { return x(0) + 0.5*x(1) - 0.55; });
      ls_gf.ProjectCoefficient(ls_func);
      GridFunctionCoefficient ls(&ls_gf);
      real_t sums[4];
      // The rule order is at least the degree of det(J), 2*dim for cubic
      // elements, so the element volumes are exact.
      CutSums(mesh, ls, order + 5, sums);
      REQUIRE(sums[0] > 0.0);
      REQUIRE(sums[1] > 0.0);
      REQUIRE(sums[3] > 0.0);
      REQUIRE(sums[0] + sums[1] == MFEM_Approx(sums[2], tol, tol));
   }
}

namespace intrules_cut
{

/// Exact integrals of a monomial (reference coordinates) over the positive
/// and negative parts of the element and over the cut, in physical space.
using ExactFunc = std::function<void(const int alpha[3], real_t &pos,
                                     real_t &neg, real_t &cut)>;

/// Check the rules of the given order for the level set @a ls on the element
/// @a Tr against the exact integrals of all monomials up to @a degree.
void CheckExact(ElementTransformation &Tr, Coefficient &ls, int order,
                int degree, const ExactFunc &exact)
{
   LinearCutIntRules cut_rules(order, ls);
   IntegrationRule ir_pos, ir_neg, ir_both, ir_cut;
   cut_rules.GetVolumeIntegrationRule(Tr, ir_pos);
   cut_rules.SetRegion(Region::NEGATIVE);
   cut_rules.GetVolumeIntegrationRule(Tr, ir_neg);
   cut_rules.SetRegion(Region::BOTH);
   cut_rules.GetVolumeIntegrationRule(Tr, ir_both);
   cut_rules.GetSurfaceIntegrationRule(Tr, ir_cut);
   Vector sw;
   cut_rules.GetSurfaceWeights(Tr, ir_cut, sw);

   REQUIRE(ir_both.GetNPoints() == ir_pos.GetNPoints() + ir_neg.GetNPoints());
   const Vector w_pos = PhysWeights(Tr, ir_pos);
   const Vector w_neg = PhysWeights(Tr, ir_neg);
   const Vector w_both = PhysWeights(Tr, ir_both);
   const Vector w_cut = PhysWeights(Tr, ir_cut, &sw);
   for (const auto &alpha : Exponents(Tr.GetDimension(), degree))
   {
      CAPTURE(alpha[0], alpha[1], alpha[2]);
      real_t pos, neg, cut;
      exact(alpha.data(), pos, neg, cut);
      const real_t I_pos = Integrate(ir_pos, w_pos, alpha.data());
      const real_t I_neg = Integrate(ir_neg, w_neg, alpha.data());
      const real_t I_both = Integrate(ir_both, w_both, alpha.data());
      const real_t I_cut = Integrate(ir_cut, w_cut, alpha.data());
      REQUIRE(I_pos == MFEM_Approx(pos, tol, tol));
      REQUIRE(I_neg == MFEM_Approx(neg, tol, tol));
      REQUIRE(I_both == MFEM_Approx(pos + neg, tol, tol));
      REQUIRE(I_cut == MFEM_Approx(cut, tol, tol));
   }
}

/// Integral of xi^a over [l, u].
real_t Monomial1D(int a, real_t l, real_t u)
{
   return (std::pow(u, a + 1) - std::pow(l, a + 1)) / (a + 1);
}

} // namespace intrules_cut

TEST_CASE("LinearCutIntRules split elements exactness",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]")
{
   const int dim = GENERATE(1, 2, 3);
   const bool mapped = GENERATE(false, true);
   const int order = GENERATE(1, 2, 4);
   CAPTURE(dim, mapped, order);

   Mesh mesh = SplitGeomMesh(dim, mapped);
   IsoparametricTransformation Tr;
   mesh.GetElementTransformation(0, &Tr);
   const Geometry::Type geom = Tr.GetGeometryType();
   Tr.SetIntPoint(&Geometries.GetCenter(geom));
   const real_t detJ = std::abs(Tr.Weight());
   if (!mapped) { REQUIRE(detJ == MFEM_Approx(1.0)); }
   // Physical per reference measure of cuts normal to each reference axis
   real_t axis_ratio[3];
   for (int d = 0; d < dim; d++)
   {
      const real_t g[3] = {real_t(d == 0), real_t(d == 1), real_t(d == 2)};
      axis_ratio[d] = AffineCutRatio(Tr, dim, g);
   }

   SECTION("Box cut by a level set in the split space")
   {
      // Level set sign at the element vertices and face centers, and
      // -sign*b at the center. It is zero on the boundary of the box
      // [1/2 - h, 1/2 + h]^dim, with h = b / (2 (1 + b)).
      const real_t b = GENERATE(1.0, 0.3, 4.0);
      const real_t sign = GENERATE(1.0, -1.0);
      CAPTURE(b, sign);
      auto fec = SplitFEC(dim, false);
      FiniteElementSpace fes(&mesh, fec.get());
      GridFunction ls_gf(&fes);
      ls_gf = sign;
      Array<int> dofs;
      fes.GetElementInteriorDofs(0, dofs);
      REQUIRE(dofs.Size() == 1);
      ls_gf(dofs[0]) = -sign * b;
      GridFunctionCoefficient ls(&ls_gf);

      const real_t h = b / (2.0 * (1.0 + b));
      const real_t l = 0.5 - h, u = 0.5 + h;
      CheckExact(Tr, ls, order, order, [&](const int alpha[3], real_t &pos,
                                           real_t &neg, real_t &cut)
      {
         real_t full = 1.0, box = 1.0;
         cut = 0.0;
         for (int d = 0; d < dim; d++)
         {
            full *= Monomial1D(alpha[d], 0.0, 1.0);
            box *= Monomial1D(alpha[d], l, u);
            // The two faces of the box normal to axis d
            real_t faces = std::pow(l, alpha[d]) + std::pow(u, alpha[d]);
            for (int e = 0; e < dim; e++)
            {
               if (e != d) { faces *= Monomial1D(alpha[e], l, u); }
            }
            cut += axis_ratio[d] * faces;
         }
         pos = detJ * ((sign > 0) ? full - box : box);
         neg = detJ * full - pos;
      });
   }

   SECTION("Plane cut")
   {
      // Level set sign*(xi_0 - c): through the interior, through the split
      // vertices (c = 0.5), along faces, very close to a face, and no cut.
      const real_t c = GENERATE(0.3, 0.5, 0.0, 1.0, 1e-9, 1.5);
      const real_t sign = GENERATE(1.0, -1.0);
      CAPTURE(c, sign);
      RefLevelSet ls(1, c, sign);
      // The cut is reported only if a vertex is negative.
      const bool has_neg_vertex = (sign > 0) ? (c > 0.0) : (c < 1.0);
      const real_t c1 = std::min(c, real_t(1.0));
      CheckExact(Tr, ls, order, order, [&](const int alpha[3], real_t &pos,
                                           real_t &neg, real_t &cut)
      {
         real_t full = 1.0, upper = Monomial1D(alpha[0], c1, 1.0);
         cut = (c <= 1.0 && has_neg_vertex) ?
               axis_ratio[0] * std::pow(c, alpha[0]) : 0.0;
         for (int d = 0; d < dim; d++)
         {
            full *= Monomial1D(alpha[d], 0.0, 1.0);
            if (d > 0)
            {
               upper *= Monomial1D(alpha[d], 0.0, 1.0);
               cut *= Monomial1D(alpha[d], 0.0, 1.0);
            }
         }
         pos = detJ * ((sign > 0) ? upper : full - upper);
         neg = detJ * full - pos;
      });
   }

   SECTION("Saddle in the reduced split space")
   {
      // Vertex values +-1 alternating, so the values at the face centers and
      // at the center are zero: the cut goes through these points, and each
      // side has half the volume. The cut consists of pieces of the planes
      // xi_d = 1/2 with reference measure 1 each (in 1D, the center point).
      auto fec = SplitFEC(dim, true);
      FiniteElementSpace fes(&mesh, fec.get());
      GridFunction ls_gf(&fes);
      Array<int> dofs;
      fes.GetElementDofs(0, dofs);
      const IntegrationRule &verts = *Geometries.GetVertices(geom);
      REQUIRE(dofs.Size() == verts.GetNPoints());
      for (int i = 0; i < dofs.Size(); i++)
      {
         const IntegrationPoint &v = verts.IntPoint(i);
         ls_gf(dofs[i]) = (2*v.x - 1) * (dim > 1 ? 2*v.y - 1 : 1.0) *
                          (dim > 2 ? 2*v.z - 1 : 1.0);
      }
      GridFunctionCoefficient ls(&ls_gf);
      real_t cut_ex = 1.0;
      if (dim > 1)
      {
         cut_ex = 0.0;
         for (int d = 0; d < dim; d++) { cut_ex += axis_ratio[d]; }
      }
      // Check the measures only
      CheckExact(Tr, ls, order, 0, [&](const int *, real_t &pos, real_t &neg,
                                       real_t &cut)
      {
         pos = neg = 0.5 * detJ;
         cut = cut_ex;
      });
   }
}

TEST_CASE("LinearCutIntRules uncut elements",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]")
{
   // An element that is not cut gets the rule of GetSplitRule(), point by
   // point, for the region that contains it.
   const Geometry::Type geom = GENERATE(Geometry::SEGMENT, Geometry::SQUARE,
                                        Geometry::CUBE, Geometry::TRIANGLE,
                                        Geometry::TETRAHEDRON);
   const real_t sign = GENERATE(1.0, -1.0);
   const int order = GENERATE(1, 3);
   CAPTURE(geom, sign, order);
   const int dim = Geometry::Dimension[geom];
   Mesh mesh = (geom == Geometry::TRIANGLE || geom == Geometry::TETRAHEDRON) ?
               SimplexMesh(dim, false) : SplitGeomMesh(dim, false);
   IsoparametricTransformation Tr;
   mesh.GetElementTransformation(0, &Tr);
   REQUIRE(Tr.GetGeometryType() == geom);

   RefLevelSet ls(1, -0.5, sign); // sign*(xi_0 + 0.5): no cut
   LinearCutIntRules cut_rules(order, ls);
   const IntegrationRule &ir_split = IntRules.GetSplitRule(geom, order);
   const Region inside = (sign > 0) ? Region::POSITIVE : Region::NEGATIVE;
   const Region outside = (sign > 0) ? Region::NEGATIVE : Region::POSITIVE;
   IntegrationRule ir;
   for (const Region region : {inside, Region::BOTH})
   {
      cut_rules.SetRegion(region);
      cut_rules.GetVolumeIntegrationRule(Tr, ir);
      REQUIRE(ir.GetNPoints() == ir_split.GetNPoints());
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
         const IntegrationPoint &ip = ir.IntPoint(i);
         const IntegrationPoint &sip = ir_split.IntPoint(i);
         REQUIRE(ip.x == MFEM_Approx(sip.x, tol, tol));
         REQUIRE(ip.y == MFEM_Approx(sip.y, tol, tol));
         REQUIRE(ip.z == MFEM_Approx(sip.z, tol, tol));
         REQUIRE(ip.weight == MFEM_Approx(sip.weight, tol, tol));
      }
   }
   cut_rules.SetRegion(outside);
   cut_rules.GetVolumeIntegrationRule(Tr, ir);
   REQUIRE(ir.GetNPoints() == 0);
   cut_rules.GetSurfaceIntegrationRule(Tr, ir);
   REQUIRE(ir.GetNPoints() == 0);
}

TEST_CASE("LinearCutIntRules cut along a split face",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]")
{
   // On a square, a level set in the split space that is zero on the diagonal
   // from vertex 0 to vertex 2, positive (slope 1) on one side and negative
   // (slope 2) on the other. The cut is the diagonal, which is made of faces
   // between sub-triangles with different level set gradients.
   const bool mapped = GENERATE(false, true);
   CAPTURE(mapped);
   Mesh mesh = SplitGeomMesh(2, mapped);
   IsoparametricTransformation Tr;
   mesh.GetElementTransformation(0, &Tr);
   Tr.SetIntPoint(&Geometries.GetCenter(Geometry::SQUARE));
   const real_t detJ = std::abs(Tr.Weight());
   const real_t g[3] = {1.0, -1.0, 0.0}; // normal to the diagonal
   const real_t cut_ex = std::sqrt(2.0) * AffineCutRatio(Tr, 2, g);

   auto fec = SplitFEC(2, false);
   FiniteElementSpace fes(&mesh, fec.get());
   GridFunction ls_gf(&fes);
   ls_gf = 0.0;
   Array<int> dofs;
   fes.GetElementDofs(0, dofs);
   REQUIRE(dofs.Size() == 5);
   ls_gf(dofs[1]) = 1.0;
   ls_gf(dofs[3]) = -2.0;
   GridFunctionCoefficient ls(&ls_gf);
   CheckExact(Tr, ls, 2, 0, [&](const int *, real_t &pos, real_t &neg,
                                real_t &cut)
   {
      pos = neg = 0.5 * detJ;
      cut = cut_ex;
   });
}

TEST_CASE("LinearCutIntRules curved split element",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]")
{
   const int dim = GENERATE(2, 3);
   CAPTURE(dim);
   Mesh mesh = SplitGeomMesh(dim, false);
   mesh.SetCurvature(2);
   mesh.Transform([](const Vector &x, Vector &y)
   {
      y = x;
      y(0) += 0.1 * x(1) * x(1);
      y(1) += 0.1 * x(0) * x(0);
      if (x.Size() == 3) { y(2) += 0.1 * x(0) * x(1); y(0) += 0.05 * x(2); }
   });
   IsoparametricTransformation Tr;
   mesh.GetElementTransformation(0, &Tr);
   const Geometry::Type geom = Tr.GetGeometryType();

   // Level set xi_0 - c in the split space: the positive part is the box
   // {xi_0 >= c} and the cut is the face {xi_0 = c}.
   const real_t c = 0.4;
   auto fec = SplitFEC(dim, false);
   FiniteElementSpace fes(&mesh, fec.get());
   GridFunction ls_gf(&fes);
   RefLevelSet ref_ls(1, c);
   // Interpolate at the nodes in reference coordinates
   const FiniteElement &fe = *fes.GetFE(0);
   Array<int> dofs;
   fes.GetElementDofs(0, dofs);
   for (int i = 0; i < fe.GetDof(); i++)
   {
      ls_gf(dofs[i]) = ref_ls.Eval(Tr, fe.GetNodes().IntPoint(i));
   }
   GridFunctionCoefficient ls(&ls_gf);

   const int order = 16;
   LinearCutIntRules cut_rules(order, ls);
   IntegrationRule ir_pos, ir_neg, ir_cut;
   cut_rules.GetVolumeIntegrationRule(Tr, ir_pos);
   cut_rules.SetRegion(Region::NEGATIVE);
   cut_rules.GetVolumeIntegrationRule(Tr, ir_neg);
   cut_rules.GetSurfaceIntegrationRule(Tr, ir_cut);
   Vector sw;
   cut_rules.GetSurfaceWeights(Tr, ir_cut, sw);
   const real_t vol_pos = PhysWeights(Tr, ir_pos).Sum();
   const real_t vol_neg = PhysWeights(Tr, ir_neg).Sum();
   const real_t cut_meas = PhysWeights(Tr, ir_cut, &sw).Sum();
   const real_t vol = PhysWeights(Tr, IntRules.Get(geom, order)).Sum();

   // Reference values with tensor Gauss rules on {xi_0 >= c} and on the cut
   // {xi_0 = c}: the volume integrand det(J) is a polynomial, and the cut
   // integrand |J t| (2D) or |J t1 x J t2| (3D) is smooth.
   const IntegrationRule &ir1 = IntRules.Get(Geometry::SEGMENT, order);
   real_t vol_ex = 0.0, cut_ex = 0.0;
   IntegrationPoint ip;
   ip.Init(0);
   const int n1 = ir1.GetNPoints();
   for (int i = 0; i < n1; i++)
   {
      const real_t x = c + (1.0 - c) * ir1.IntPoint(i).x;
      const real_t wx = (1.0 - c) * ir1.IntPoint(i).weight;
      for (int j = 0; j < n1; j++)
      {
         const real_t y = ir1.IntPoint(j).x, wy = ir1.IntPoint(j).weight;
         for (int k = 0; k < (dim == 3 ? n1 : 1); k++)
         {
            const real_t z = (dim == 3) ? ir1.IntPoint(k).x : 0.0;
            const real_t wz = (dim == 3) ? ir1.IntPoint(k).weight : 1.0;
            ip.Set3(x, y, z);
            Tr.SetIntPoint(&ip);
            vol_ex += wx * wy * wz * Tr.Weight();
            if (i > 0) { continue; }
            ip.Set3(c, y, z);
            Tr.SetIntPoint(&ip);
            const DenseMatrix &J = Tr.Jacobian();
            if (dim == 2)
            {
               cut_ex += wy * std::hypot(J(0, 1), J(1, 1));
            }
            else
            {
               Vector t1(3), t2(3), n(3);
               J.GetColumn(1, t1);
               J.GetColumn(2, t2);
               t1.cross3D(t2, n);
               cut_ex += wy * wz * n.Norml2();
            }
         }
      }
   }
   REQUIRE(vol_pos == MFEM_Approx(vol_ex, tol, tol));
   REQUIRE(vol_pos + vol_neg == MFEM_Approx(vol, tol, tol));
#ifdef MFEM_USE_SINGLE
   REQUIRE(cut_meas == MFEM_Approx(cut_ex, tol, tol));
#else
   REQUIRE(cut_meas == MFEM_Approx(cut_ex, 1e-9, 1e-9));
#endif
}

TEST_CASE("LinearCutIntRules split mesh conservation",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]")
{
   const int dim = GENERATE(1, 2, 3);
   const bool reduced = GENERATE(false, true);
   CAPTURE(dim, reduced);
   auto fec = SplitFEC(dim, reduced);

   SECTION("Affine mesh, plane level set")
   {
      const bool along_faces = GENERATE(false, true);
      const int order = GENERATE(1, 3);
      CAPTURE(along_faces, order);
      std::function<real_t(const Vector &)> ls_func;
      real_t pos_ex, cut_ex;
      Mesh mesh = PlaneCutMesh(dim, along_faces, true, ls_func, pos_ex,
                               cut_ex);
      FiniteElementSpace fes(&mesh, fec.get());
      GridFunction ls_gf(&fes);
      FunctionCoefficient ls_coef(ls_func);
      ls_gf.ProjectCoefficient(ls_coef);
      GridFunctionCoefficient ls(&ls_gf);
      real_t sums[4];
      CutSums(mesh, ls, order, sums);
      REQUIRE(sums[2] == MFEM_Approx(1.0, tol, tol));
      REQUIRE(sums[0] + sums[1] == MFEM_Approx(sums[2], tol, tol));
      REQUIRE(sums[0] == MFEM_Approx(pos_ex, tol, tol));
      REQUIRE(sums[3] == MFEM_Approx(cut_ex, tol, tol));
   }

   SECTION("Affine mesh, circle or sphere level set")
   {
      const int n = (dim == 3) ? 4 : 8;
      Mesh mesh = (dim == 1) ? Mesh::MakeCartesian1D(n) :
                  (dim == 2) ?
                  Mesh::MakeCartesian2D(n, n, Element::QUADRILATERAL) :
                  Mesh::MakeCartesian3D(n, n, n, Element::HEXAHEDRON);
      FiniteElementSpace fes(&mesh, fec.get());
      GridFunction ls_gf(&fes);
      FunctionCoefficient ls_coef([](const Vector &x)
      {
         real_t r2 = 0.0;
         for (int d = 0; d < x.Size(); d++)
         {
            r2 += (x(d) - 0.45) * (x(d) - 0.45);
         }
         return std::sqrt(r2) - 0.3;
      });
      ls_gf.ProjectCoefficient(ls_coef);
      GridFunctionCoefficient ls(&ls_gf);
      real_t sums[4];
      CutSums(mesh, ls, 2, sums);
      REQUIRE(sums[1] > 0.0);
      REQUIRE(sums[3] > 0.0);
      REQUIRE(sums[2] == MFEM_Approx(1.0, tol, tol));
      REQUIRE(sums[0] + sums[1] == MFEM_Approx(sums[2], tol, tol));
   }

   SECTION("Curved mesh")
   {
      if (dim == 1) { return; }
      Mesh mesh = (dim == 2) ?
                  Mesh::MakeCartesian2D(3, 3, Element::QUADRILATERAL) :
                  Mesh::MakeCartesian3D(2, 2, 2, Element::HEXAHEDRON);
      mesh.SetCurvature(2);
      mesh.Transform([](const Vector &x, Vector &y)
      {
         y = x;
         for (int d = 0; d < x.Size(); d++)
         {
            y(d) += 0.05 * std::sin(M_PI * x((d + 1) % x.Size()));
         }
      });
      FiniteElementSpace fes(&mesh, fec.get());
      GridFunction ls_gf(&fes);
      FunctionCoefficient ls_coef([](const Vector &x)
      { return x(0) + 0.5*x(1) - 0.55; });
      ls_gf.ProjectCoefficient(ls_coef);
      GridFunctionCoefficient ls(&ls_gf);
      real_t sums[4];
      // The rule order is at least the total degree of det(J) for quadratic
      // elements, 6 in 2D and 15 in 3D, so the volumes are exact.
      CutSums(mesh, ls, (dim == 2) ? 6 : 15, sums);
      REQUIRE(sums[0] > 0.0);
      REQUIRE(sums[1] > 0.0);
      REQUIRE(sums[3] > 0.0);
      REQUIRE(sums[0] + sums[1] == MFEM_Approx(sums[2], tol, tol));
   }
}

#ifdef MFEM_USE_MPI

TEST_CASE("LinearCutIntRules parallel mesh conservation",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]"
          "[Parallel]")
{
   const int dim = GENERATE(2, 3);
   const bool along_faces = GENERATE(false, true);
   CAPTURE(dim, along_faces);
   std::function<real_t(const Vector &)> ls_func;
   real_t pos_ex, cut_ex;
   Mesh mesh = PlaneCutMesh(dim, along_faces, false, ls_func, pos_ex,
                            cut_ex);
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();
   FunctionCoefficient ls(ls_func);
   real_t loc[4], glob[4];
   CutSums(pmesh, ls, 2, loc);
   MPI_Allreduce(loc, glob, 4, MPITypeMap<real_t>::mpi_type, MPI_SUM,
                 MPI_COMM_WORLD);
   REQUIRE(glob[2] == MFEM_Approx(1.0, tol, tol));
   REQUIRE(glob[0] + glob[1] == MFEM_Approx(glob[2], tol, tol));
   REQUIRE(glob[0] == MFEM_Approx(pos_ex, tol, tol));
   REQUIRE(glob[3] == MFEM_Approx(cut_ex, tol, tol));
}

TEST_CASE("LinearCutIntRules parallel split mesh conservation",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]"
          "[Parallel]")
{
   const int dim = GENERATE(2, 3);
   const bool reduced = GENERATE(false, true);
   const bool along_faces = GENERATE(false, true);
   CAPTURE(dim, reduced, along_faces);
   std::function<real_t(const Vector &)> ls_func;
   real_t pos_ex, cut_ex;
   Mesh mesh = PlaneCutMesh(dim, along_faces, true, ls_func, pos_ex, cut_ex);
   ParMesh pmesh(MPI_COMM_WORLD, mesh);
   mesh.Clear();
   auto fec = SplitFEC(dim, reduced);
   ParFiniteElementSpace pfes(&pmesh, fec.get());
   ParGridFunction ls_gf(&pfes);
   FunctionCoefficient ls_coef(ls_func);
   ls_gf.ProjectCoefficient(ls_coef);
   GridFunctionCoefficient ls(&ls_gf);
   real_t loc[4], glob[4];
   CutSums(pmesh, ls, 2, loc);
   MPI_Allreduce(loc, glob, 4, MPITypeMap<real_t>::mpi_type, MPI_SUM,
                 MPI_COMM_WORLD);
   REQUIRE(glob[2] == MFEM_Approx(1.0, tol, tol));
   REQUIRE(glob[0] + glob[1] == MFEM_Approx(glob[2], tol, tol));
   REQUIRE(glob[0] == MFEM_Approx(pos_ex, tol, tol));
   REQUIRE(glob[3] == MFEM_Approx(cut_ex, tol, tol));
}

#endif // MFEM_USE_MPI

TEST_CASE("CutIntegrationRules invalid input",
          "[IntegrationRules][CutIntegrationRules][LinearCutIntRules]")
{
   Mesh tri_mesh = SimplexMesh(2, false);
   Mesh quad_mesh = Mesh::MakeCartesian2D(1, 1, Element::QUADRILATERAL);
   Mesh wedge_mesh = Mesh::MakeCartesian3D(1, 1, 1, Element::WEDGE);
   IsoparametricTransformation Tr_tri, Tr_quad, Tr_wedge;
   tri_mesh.GetElementTransformation(0, &Tr_tri);
   quad_mesh.GetElementTransformation(0, &Tr_quad);
   wedge_mesh.GetElementTransformation(0, &Tr_wedge);
   RefLevelSet ls(1, 0.4);
   IntegrationRule ir;

   LinearCutIntRules cut_rules(2, ls);
   REQUIRE(cut_rules.GetRegion() == Region::POSITIVE);
#ifdef MFEM_USE_LAPACK
   MomentFittingIntRules mf_rules(2, ls, 2);
   REQUIRE(mf_rules.GetRegion() == Region::POSITIVE);
#endif

#ifdef MFEM_USE_EXCEPTIONS
   // Unsupported geometry
   REQUIRE_THROWS(cut_rules.GetVolumeIntegrationRule(Tr_wedge, ir));
   REQUIRE_THROWS(cut_rules.GetSurfaceIntegrationRule(Tr_wedge, ir));

   // Level set that is not linear in reference coordinates
   RefQuadraticLevelSet ls_quad;
   LinearCutIntRules quad_rules(2, ls_quad);
   REQUIRE_THROWS(quad_rules.GetVolumeIntegrationRule(Tr_tri, ir));
   REQUIRE_THROWS(quad_rules.GetSurfaceIntegrationRule(Tr_tri, ir));
   Vector sw;
   REQUIRE_THROWS(quad_rules.GetSurfaceWeights(Tr_tri, ir, sw));
   REQUIRE_NOTHROW(cut_rules.GetVolumeIntegrationRule(Tr_tri, ir));

   // Level set that is bilinear, not linear on the sub-simplices of a square
   FunctionCoefficient ls_bilin([](const Vector &x)
   { return x(0) * x(1) - 0.2; });
   LinearCutIntRules bilin_rules(2, ls_bilin);
   REQUIRE_THROWS(bilin_rules.GetVolumeIntegrationRule(Tr_quad, ir));
   REQUIRE_NOTHROW(cut_rules.GetVolumeIntegrationRule(Tr_quad, ir));

#ifdef MFEM_USE_LAPACK
   // MomentFittingIntRules supports only Region::POSITIVE
   REQUIRE_NOTHROW(mf_rules.GetVolumeIntegrationRule(Tr_quad, ir));
   mf_rules.SetRegion(Region::NEGATIVE);
   REQUIRE_THROWS(mf_rules.GetVolumeIntegrationRule(Tr_quad, ir));
   mf_rules.SetRegion(Region::BOTH);
   REQUIRE_THROWS(mf_rules.GetVolumeIntegrationRule(Tr_quad, ir));
#endif
#endif // MFEM_USE_EXCEPTIONS
}
