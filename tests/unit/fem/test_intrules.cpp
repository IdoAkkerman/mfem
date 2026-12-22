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
using namespace mfem;

#include "unit_tests.hpp"

#include <algorithm>
#include <vector>

// You typically want to start by testing things one object at a time.
TEST_CASE("Integration rule container with no refinement", "[IntegrationRules]")
{
   // This code is automatically re-executed for all of the sections.
   IntegrationRules my_intrules(0, Quadrature1D::GaussLegendre);
   IntegrationRule single_point_rule(1);
   const IntegrationRule *ir;

   // The tests will be reported in these sections.
   // Each REQUIRE counts as an assertion.
   // true = pass, false = fail
   SECTION("can set int rules in empty container")
   {
      single_point_rule[0].weight = 1.0;
      my_intrules.SetOwnRules(0);

      my_intrules.Set(Geometry::SEGMENT, 0, single_point_rule);
      ir = &my_intrules.Get(Geometry::SEGMENT, 0);

      REQUIRE(ir->Size() == 1);
      REQUIRE(ir->IntPoint(0).weight == 1.0);
   }

   SECTION("user set int rules really are owned by the user")
   {
      // Set up a custom int rule and put it in the container
      single_point_rule[0].weight = 1.0;
      my_intrules.SetOwnRules(0);
      my_intrules.Set(Geometry::SEGMENT, 0, single_point_rule);

      // Alter the int rule
      single_point_rule[0].weight = 2.0;

      // Test ownership by making sure that the int rule has changed
      ir = &my_intrules.Get(Geometry::SEGMENT, 0);
      REQUIRE(ir->IntPoint(0).weight == 2.0);
   }

   SECTION("point int rules 0, 1 accessible")
   {
      ir = &my_intrules.Get(Geometry::POINT, 0);
      REQUIRE(ir->Size() == 1);

      ir = &my_intrules.Get(Geometry::POINT, 1);
      REQUIRE(ir->Size() == 1);
   }

   // Can't really unit test these because it will crash due to
   // a null pointer dereference if it doesn't work.  This will
   // force the crash in the unit tests though.
   SECTION("resize of the SEGMENT int rule array")
   {
      ir = &my_intrules.Get(Geometry::SEGMENT, 100);
      REQUIRE(true);
   }

   SECTION("setting the integration point index works")
   {
      ir = &my_intrules.Get(Geometry::CUBE, 5);
      for (int i = 0; i < ir->Size(); i++)
      {
         REQUIRE(ir->IntPoint(i).index == i);
      }
   }

   SECTION("intrules up to order 16 accessible")
   {
      for (int order = 0; order <= 16; order ++)
      {
         // Do this in reverse the usual order to make sure that
         // the higher dimension cases are causing their constituent
         // lower dimension cases to lazily create properly.
         my_intrules.Get(Geometry::CUBE,        order);
         my_intrules.Get(Geometry::TETRAHEDRON, order);
         my_intrules.Get(Geometry::SQUARE,      order);
         my_intrules.Get(Geometry::TRIANGLE,    order);
         my_intrules.Get(Geometry::SEGMENT,     order);
      }
      REQUIRE(true);
   }
}


TEST_CASE("Integration rule ownership", "[IntegrationRules]")
{
   IntegrationRules rules;
   // The registry owns and deletes the rule.
   rules.Set(Geometry::PRISM, 4, *new IntegrationRule(3));

   REQUIRE(rules.IsUserSet(Geometry::PRISM, 4));
   REQUIRE(!rules.IsUserSet(Geometry::PRISM, 5));

   rules.Get(Geometry::TETRAHEDRON, 4);
   REQUIRE(!rules.IsUserSet(Geometry::TETRAHEDRON, 4));
}


TEST_CASE("Integration rule order initialization", "[IntegrationRules]")
{
   constexpr int refined = 0;
   IntegrationRules intrules(refined, Quadrature1D::GaussLegendre);

   SECTION("Segment rule constructed by accessing square rule")
   {
      auto &quad5_ir = intrules.Get(Geometry::SQUARE, 5);
      REQUIRE(quad5_ir.GetOrder() >= 5);
      // The segment integration rule of order 5 is lazy constructed when we get
      // the square integration rule of order 5. Make sure its order was
      // properly set:
      auto &line5_ir = intrules.Get(Geometry::SEGMENT, 5);
      REQUIRE(line5_ir.GetOrder() >= 5);
   }

   SECTION("Segment rule constructed by accessing cube rule")
   {
      auto &hex7_ir = intrules.Get(Geometry::CUBE, 7);
      REQUIRE(hex7_ir.GetOrder() >= 7);
      // The segment integration rule of order 7 is lazy constructed when we get
      // the cube integration rule of order 7. Make sure its order was properly
      // set:
      auto &line7_ir = intrules.Get(Geometry::SEGMENT, 7);
      REQUIRE(line7_ir.GetOrder() >= 7);
   }

   SECTION("Segment and triangle rules constructed by accessing prism rule")
   {
      auto &prism3_ir = intrules.Get(Geometry::PRISM, 3);
      REQUIRE(prism3_ir.GetOrder() >= 3);
      // The segment integration rule of order 3 is lazy constructed when we get
      // the prism integration rule of order 3. Make sure its order was properly
      // set:
      auto &line3_ir = intrules.Get(Geometry::SEGMENT, 3);
      REQUIRE(line3_ir.GetOrder() >= 3);
      // The triangle integration rule of order 3 is lazy constructed when we
      // get the prism integration rule of order 3. Make sure its order was
      // properly set:
      auto &tri3_ir = intrules.Get(Geometry::TRIANGLE, 3);
      REQUIRE(tri3_ir.GetOrder() >= 3);
   }
}


TEST_CASE("Integration rule weights",
          "[IntegrationRules]")
{
   // This code is automatically re-executed for all of the sections.
   IntegrationRules my_intrules(0, Quadrature1D::GaussLegendre);
   const IntegrationRule *ir;

   auto geom  = GENERATE(Geometry::SEGMENT,
                         Geometry::TRIANGLE, Geometry::SQUARE,
                         Geometry::TETRAHEDRON, Geometry::CUBE,
                         Geometry::PRISM, Geometry::PYRAMID);
   auto order = GENERATE(1, 2, 3, 4, 5);

   CAPTURE(geom);
   CAPTURE(order);

   ir = &my_intrules.Get(geom, 2*order - 1);

   real_t weight_sum = 0.0;
   for (int j = 0; j < ir->GetNPoints(); j++)
   {
      const IntegrationPoint &ip = ir->IntPoint(j);
      weight_sum += ip.weight;
   }
   REQUIRE(Geometry::Volume[geom] == MFEM_Approx(weight_sum));
}

// Test the Gauss-Jacobi rules over a range of alpha and beta. The n-point rule is
// exact for integrands of the form
//       x^beta * (1-x)^alpha * p(x),
// where p(x) is a degree 2*n-1 polynomial. We test monomials up to degree 2*n-1 here,
// meaning that the exact integral is given by Beta(beta+2*n, alpha+1).
TEST_CASE("Gauss-Jacobi integration rules", "[GaussJacobiRules]")
{
   const auto alpha = GENERATE(-0.25, 0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75,
                               2.0, 2.25, 2.5, 2.75, 3.0, 3.25, 3.5, 3.75, 4.0);
   const auto beta = GENERATE(-0.25, 0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75,
                              2.0, 2.25, 2.5, 2.75, 3.0, 3.25, 3.5, 3.75, 4.0);

   for (int np = 1; np <= 50; np++)
   {
      const int p = 2*np - 1;
      IntegrationRule ir_a_b;
      QuadratureFunctions1D::GaussJacobi(np, alpha, beta, &ir_a_b);
      // Gauss-Jacobi rule (alpha,beta) is exact up to polynomials of degree 2*np-1
      for (int n = 0; n <= p; n++)
      {
         double integral = 0.0;
         for (int i = 0; i < ir_a_b.GetNPoints(); i++)
         {
            const IntegrationPoint &ip = ir_a_b.IntPoint(i);
            integral += ip.weight * pow(ip.x, n);
         }
         double exact = std::tgamma(beta+n+1) * std::tgamma(alpha+1) / std::tgamma(
                           alpha+n+2+beta);
         // use tgamma instead of beta for compliance with C++11 standard
         double relerr = 1. - integral/exact;

         INFO("p=" << n << ", alpha=" << alpha << ", beta=" << beta);
         REQUIRE(fabs(relerr) < 1e-11);
      }
   }
}


double poly2d(const IntegrationPoint &ip, int m, int n)
{
   return pow(ip.x, m)*pow(ip.y, n);
   // exact integral over the reference triangle is
   // m!n!/(m+n+2)! = 1/binom(m+n,m)/(m+n+1)/(m+n+2)
}

double apoly2d(const IntegrationPoint &ip, int i, int j, int k)
{
   return pow(1. - ip.x - ip.y, i)*pow(ip.x, j)*pow(ip.y, k);
   // exact integral over the reference triangle is (with p = i+j+k)
   // i!j!k!/(p+2)! = 1/binom(p,i+j)/binom(i+j,i)/(p+1)/(p+2)
}

double poly3d(const IntegrationPoint &ip, int l, int m, int n)
{
   return pow(ip.x, l)*pow(ip.y, m)*pow(ip.z, n);
   // exact integral over the reference tetrahedron is (with p = l+m+n)
   // l!m!n!/(p+3)! = 1/binom(p,l+m)/binom(l+m,l)/(p+1)/(p+2)/(p+3)
}

TEST_CASE("Simplex integration rules", "[SimplexRules]")
{
   // This code is automatically re-executed for all of the sections.
   IntegrationRules my_intrules(0, Quadrature1D::GaussLegendre);
   IntegrationRule single_point_rule(1);

   const int maxn = 32;
   int binom[maxn+1][maxn+1];
   for (int n = 0; n <= maxn; n++)
   {
      binom[n][0] = binom[n][n] = 1;
      for (int k = 1; k < n; k++)
      {
         binom[n][k] = binom[n-1][k] + binom[n-1][k-1];
      }
   }

   SECTION("low triangle integration error on reference element for f=x^m y^n, where m+n <= p")
   {
      for (int order = 0; order <= 25; order++)
      {
         const IntegrationRule &ir = IntRules.Get(Geometry::TRIANGLE, order);

         // using the monomial basis: x^m y^n, 0 <= m+n <= order
         for (int p = 0; p <= order; p++)
         {
            for (int m = p; m >= 0; m--)
            {
               int n = p - m;

               double integral = 0.0;
               for (int i = 0; i < ir.GetNPoints(); i++)
               {
                  const IntegrationPoint &ip = ir.IntPoint(i);
                  integral += ip.weight*poly2d(ip, m, n);
               }

               double exact = 1.0/binom[p][m]/(p + 1)/(p + 2);
               double relerr = 1. - integral/exact;

               // If a test fails any INFO statements preceding the REQUIRE are displayed
               INFO("p=" << p << ", m=" << m << ", n=" << n);
               REQUIRE(fabs(relerr) < 1e-11);
            }
         }
      }
   }

   SECTION("low tet integration error on reference element for f=x^l y^m z^n, where l+m+n <= p")
   {
      for (int order = 0; order <= 21; order++)
      {
         const IntegrationRule &ir = IntRules.Get(Geometry::TETRAHEDRON, order);

         for (int p = 0; p <= order; p++)
         {
            for (int l = p; l >= 0; l--)
            {
               for (int m = p - l; m >= 0; m--)
               {
                  int n = p - l - m;

                  double integral = 0.0;
                  for (int i = 0; i < ir.GetNPoints(); i++)
                  {
                     const IntegrationPoint &ip = ir.IntPoint(i);
                     integral += ip.weight*poly3d(ip, l, m, n);
                  }

                  double exact = 1.0/binom[p][l+m]/binom[l+m][l]/(p+1)/(p+2)/(p+3);
                  double relerr = 1. - integral/exact;

                  // If a test fails any INFO statements preceding the REQUIRE are displayed
                  INFO("p=" << p << ", l=" << l << ", m=" << m << ", n=" << n);
                  REQUIRE(fabs(relerr) < 1e-11);
               }
            }
         }
      }
   }
}

TEST_CASE("Stroud conical quadrature rules in a simplex",
          "[SimplexRules][StroudRules]")
{
   const int maxn = 32;
   int binom[maxn+1][maxn+1];
   for (int n = 0; n <= maxn; n++)
   {
      binom[n][0] = binom[n][n] = 1;
      for (int k = 1; k < n; k++)
      {
         binom[n][k] = binom[n-1][k] + binom[n-1][k-1];
      }
   }

   SECTION("low triangle integration error on reference element for f=x^m y^n, where m+n <= p")
   {
      for (int order = 0; order <= 25; order++)
      {
         const IntegrationRule &ir = StroudIntRules.Get(Geometry::TRIANGLE, order);

         // using the monomial basis: x^m y^n, 0 <= m+n <= order
         for (int p = 0; p <= order; p++)
         {
            for (int m = p; m >= 0; m--)
            {
               int n = p - m;

               double integral = 0.0;
               for (int i = 0; i < ir.GetNPoints(); i++)
               {
                  const IntegrationPoint &ip = ir.IntPoint(i);
                  integral += ip.weight*poly2d(ip, m, n);
               }

               double exact = 1.0/binom[p][m]/(p + 1)/(p + 2);
               double relerr = 1. - integral/exact;

               // If a test fails any INFO statements preceding the REQUIRE are displayed
               INFO("p=" << p << ", m=" << m << ", n=" << n);
               REQUIRE(fabs(relerr) < 1e-11);
            }
         }
      }
   }

   SECTION("low tet integration error on reference element for f=x^l y^m z^n, where l+m+n <= p")
   {
      for (int order = 0; order <= 21; order++)
      {
         const IntegrationRule &ir = StroudIntRules.Get(Geometry::TETRAHEDRON, order);

         for (int p = 0; p <= order; p++)
         {
            for (int l = p; l >= 0; l--)
            {
               for (int m = p - l; m >= 0; m--)
               {
                  int n = p - l - m;

                  double integral = 0.0;
                  for (int i = 0; i < ir.GetNPoints(); i++)
                  {
                     const IntegrationPoint &ip = ir.IntPoint(i);
                     integral += ip.weight*poly3d(ip, l, m, n);
                  }

                  double exact = 1.0/binom[p][l+m]/binom[l+m][l]/(p+1)/(p+2)/(p+3);
                  double relerr = 1. - integral/exact;

                  // If a test fails any INFO statements preceding the REQUIRE are displayed
                  INFO("p=" << p << ", l=" << l << ", m=" << m << ", n=" << n);
                  REQUIRE(fabs(relerr) < 1e-11);
               }
            }
         }
      }
   }
}


// Monomial exactness is tested by [SimplexRules] above, which now uses
// positive-weight rules by default. The tests below verify properties
// specific to the positive-weight rules: weight positivity, stability,
// and interior point placement.

TEST_CASE("Simplex rule positivity", "[IntegrationRules]")
{
   IntegrationRules rules;

   SECTION("triangle rules have all positive weights for orders 0-25")
   {
      for (int order = 0; order <= 25; order++)
      {
         const IntegrationRule &ir = rules.Get(Geometry::TRIANGLE, order);
         for (int i = 0; i < ir.GetNPoints(); i++)
         {
            INFO("order=" << order << ", point=" << i);
            REQUIRE(ir.IntPoint(i).weight > 0.0);
         }
      }
   }

   SECTION("tet rules have all positive weights for orders 0-20")
   {
      for (int order = 0; order <= 20; order++)
      {
         const IntegrationRule &ir =
            rules.Get(Geometry::TETRAHEDRON, order);
         for (int i = 0; i < ir.GetNPoints(); i++)
         {
            INFO("order=" << order << ", point=" << i);
            REQUIRE(ir.IntPoint(i).weight > 0.0);
         }
      }
   }
}

// Integral over [-1/2,1/2]^n of max_i |t_i|^p * prod_i t_i^k[i]. The cube is
// the union of 2n pyramids, one per face, with apex at the center; on the
// pyramids of the faces t_i = -1/2 and t_i = 1/2, max_j |t_j| = |t_i|.
static real_t MaxNormMonomialIntegral(int n, int p, const int *k)
{
   int N = p + n - 1;
   for (int i = 0; i < n; i++)
   {
      if (k[i] % 2) { return 0.0; }
      N += k[i];
   }
   real_t integral = 0.0;
   for (int i = 0; i < n; i++)
   {
      // The two pyramids of the faces t_i = -1/2 and t_i = 1/2.
      real_t pyramids = 2.0 * std::pow(0.5, N + 1) / (N + 1);
      for (int j = 0; j < n; j++)
      {
         if (j != i) { pyramids *= 2.0 / (k[j] + 1); }
      }
      integral += pyramids;
   }
   return integral;
}

TEST_CASE("Split integration rules", "[IntegrationRules][SplitRules]")
{
   IntegrationRules rules;

   const Geometry::Type split_geoms[] =
   { Geometry::SEGMENT, Geometry::SQUARE, Geometry::CUBE };
   const Geometry::Type sub_geoms[] =
   { Geometry::SEGMENT, Geometry::TRIANGLE, Geometry::TETRAHEDRON };
   const int num_sub[] = { 2, 4, 24 };
   const int max_order[] = { 12, 10, 6 };

   SECTION("simplices return the standard rule")
   {
      REQUIRE(&rules.GetSplitRule(Geometry::POINT, 0) ==
              &rules.Get(Geometry::POINT, 0));
      for (int order = 0; order <= 10; order++)
      {
         REQUIRE(&rules.GetSplitRule(Geometry::TRIANGLE, order) ==
                 &rules.Get(Geometry::TRIANGLE, order));
         REQUIRE(&rules.GetSplitRule(Geometry::TETRAHEDRON, order) ==
                 &rules.Get(Geometry::TETRAHEDRON, order));
      }
   }

   SECTION("points, weights and caching")
   {
      for (int g = 0; g < 3; g++)
      {
         const Geometry::Type geom = split_geoms[g];
         for (int order = 0; order <= max_order[g]; order++)
         {
            INFO("geom=" << geom << ", order=" << order);
            const IntegrationRule &ir = rules.GetSplitRule(geom, order);
            const IntegrationRule &sub_ir = rules.Get(sub_geoms[g], order);
            REQUIRE(&rules.GetSplitRule(geom, order) == &ir);
            REQUIRE(ir.GetNPoints() == num_sub[g] * sub_ir.GetNPoints());
            REQUIRE(ir.GetOrder() == sub_ir.GetOrder());
            REQUIRE(ir.GetOrder() >= order);

            real_t sum = 0.0;
            for (int i = 0; i < ir.GetNPoints(); i++)
            {
               const IntegrationPoint &ip = ir.IntPoint(i);
               REQUIRE(ip.index == i);
               REQUIRE(ip.weight > 0.0);
               REQUIRE(Geometry::CheckPoint(geom, ip));
               sum += ip.weight;
            }
            REQUIRE(sum == MFEM_Approx(Geometry::Volume[geom]));
         }
      }
      // A negative order is treated as order 0.
      REQUIRE(&rules.GetSplitRule(Geometry::SQUARE, -1) ==
              &rules.GetSplitRule(Geometry::SQUARE, 0));
   }

   SECTION("closed 1D rules")
   {
      // Gauss-Lobatto segment rules put points at the split point; the rule
      // is still exact for |x - 1/2|^p.
      IntegrationRules gll_rules(0, Quadrature1D::GaussLobatto);
      for (int order = 1; order <= 7; order++)
      {
         const IntegrationRule &ir =
            gll_rules.GetSplitRule(Geometry::SEGMENT, order);
         const int k = 0;
         for (int p = 0; p <= order; p++)
         {
            real_t integral = 0.0;
            for (int i = 0; i < ir.GetNPoints(); i++)
            {
               const IntegrationPoint &ip = ir.IntPoint(i);
               integral += ip.weight * std::pow(std::abs(ip.x - 0.5), p);
            }
            INFO("order=" << order << ", p=" << p);
            REQUIRE(integral == MFEM_Approx(MaxNormMonomialIntegral(1, p, &k)));
         }
      }
   }

   SECTION("global IntRules")
   {
      const IntegrationRule &ir = IntRules.GetSplitRule(Geometry::SQUARE, 3);
      REQUIRE(&IntRules.GetSplitRule(Geometry::SQUARE, 3) == &ir);
      REQUIRE(ir.GetNPoints() ==
              4 * IntRules.Get(Geometry::TRIANGLE, 3).GetNPoints());
   }

   SECTION("exact for piecewise polynomials on the sub-simplices")
   {
      // With t = x - 1/2, f = max_{d in S} |t_d|^p * prod_d t_d^k[d] is a
      // polynomial of degree p + |k| on each sub-simplex for the sets S below.
      // In the cube, S = xyz is linear on each face pyramid and S = xy, yz, zx
      // test the split of the faces into triangles.
      for (int g = 0; g < 3; g++)
      {
         const Geometry::Type geom = split_geoms[g];
         const int dim = Geometry::Dimension[geom];
         std::vector<std::vector<int>> sets;
         if (dim == 1) { sets = { {0} }; }
         if (dim == 2) { sets = { {0, 1} }; }
         if (dim == 3) { sets = { {0, 1, 2}, {0, 1}, {1, 2}, {2, 0} }; }

         for (int order = 0; order <= max_order[g]; order++)
         {
            const IntegrationRule &ir = rules.GetSplitRule(geom, order);
            for (const std::vector<int> &S : sets)
            {
               const int n = int(S.size());
               const int k_max[3] = { order, dim > 1 ? order : 0,
                                      dim > 2 ? order : 0
                                    };
               int k[3];
               for (k[0] = 0; k[0] <= k_max[0]; k[0]++)
               {
                  for (k[1] = 0; k[1] <= k_max[1]; k[1]++)
                  {
                     for (k[2] = 0; k[2] <= k_max[2]; k[2]++)
                     {
                        const int p = order - k[0] - k[1] - k[2];
                        if (p < 0) { continue; }

                        // Exact integral: the factor over S, times the 1D
                        // integrals over the other coordinates.
                        int k_S[3];
                        for (int i = 0; i < n; i++) { k_S[i] = k[S[i]]; }
                        real_t exact = MaxNormMonomialIntegral(n, p, k_S);
                        for (int d = 0; d < dim; d++)
                        {
                           if (std::find(S.begin(), S.end(), d) == S.end())
                           {
                              exact *= MaxNormMonomialIntegral(1, 0, &k[d]);
                           }
                        }

                        real_t integral = 0.0;
                        for (int i = 0; i < ir.GetNPoints(); i++)
                        {
                           const IntegrationPoint &ip = ir.IntPoint(i);
                           const real_t t[3] = { ip.x - 0.5, ip.y - 0.5,
                                                 ip.z - 0.5
                                               };
                           real_t r = 0.0;
                           for (int d : S) { r = std::max(r, std::abs(t[d])); }
                           real_t f = std::pow(r, p);
                           for (int d = 0; d < dim; d++)
                           {
                              f *= std::pow(t[d], k[d]);
                           }
                           integral += ip.weight * f;
                        }

                        INFO("geom=" << geom << ", order=" << order
                             << ", |S|=" << n << ", p=" << p << ", k=("
                             << k[0] << "," << k[1] << "," << k[2] << ")");
                        REQUIRE(std::abs(integral - exact) <=
                                1e-14 + 1e-12 * std::abs(exact));
                     }
                  }
               }
            }
         }
      }
   }

   SECTION("invariant under the symmetries of the reference element")
   {
      // The symmetries of the segment, square and cube: permutations of the
      // coordinates combined with reflections x_d -> 1 - x_d.
      for (int g = 0; g < 3; g++)
      {
         const Geometry::Type geom = split_geoms[g];
         const int dim = Geometry::Dimension[geom];
         for (int order = 0; order <= max_order[g]; order++)
         {
            const IntegrationRule &ir = rules.GetSplitRule(geom, order);
            const int np = ir.GetNPoints();
            int perm[3] = { 0, 1, 2 };
            do
            {
               for (int flip = 0; flip < (1 << dim); flip++)
               {
                  // Each mapped point must match a point with the same weight.
                  int num_matched = 0;
                  for (int i = 0; i < np; i++)
                  {
                     real_t x[3], y[3], z[3];
                     ir.IntPoint(i).Get(x, dim);
                     for (int d = 0; d < dim; d++)
                     {
                        y[d] = (flip & (1 << d)) ? 1.0 - x[perm[d]] : x[perm[d]];
                     }
                     for (int j = 0; j < np; j++)
                     {
                        ir.IntPoint(j).Get(z, dim);
                        real_t dist = 0.0;
                        for (int d = 0; d < dim; d++)
                        {
                           dist = std::max(dist, std::abs(y[d] - z[d]));
                        }
                        const real_t dw = ir.IntPoint(j).weight -
                                          ir.IntPoint(i).weight;
                        if (dist < 1e-12 && std::abs(dw) < 1e-14)
                        {
                           num_matched++;
                           break;
                        }
                     }
                  }
                  INFO("geom=" << geom << ", order=" << order << ", perm=("
                       << perm[0] << "," << perm[1] << "," << perm[2]
                       << "), flip=" << flip);
                  REQUIRE(num_matched == np);
               }
            }
            while (std::next_permutation(perm, perm + dim));
         }
      }
   }

#ifdef MFEM_USE_EXCEPTIONS
   SECTION("prisms and pyramids are not supported")
   {
      REQUIRE_THROWS(rules.GetSplitRule(Geometry::PRISM, 2));
      REQUIRE_THROWS(rules.GetSplitRule(Geometry::PYRAMID, 2));
   }
#endif
}


