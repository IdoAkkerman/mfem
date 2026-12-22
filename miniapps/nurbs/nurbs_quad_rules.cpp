//                    MFEM NURBS quadrature rule construction
//
// Compile with: make nurbs_quad_rules
//
// Sample runs:  nurbs_quad_rules -p 2 -ne 16 -type 2 -Q 2
//               nurbs_quad_rules -p 3 -ne 16 -type 3 -Q 3 -tref 2
//               nurbs_quad_rules -p 3 -ne 16 -grade 1.2 -target both
//               nurbs_quad_rules -scan -pmin 2 -pmax 5 -ne 16
//
// Description:  This miniapp constructs 1D quadrature rules on a NURBS patch
//               with a fixed number of points per element, using the class
//               NURBSPatchRule1D, and reports how well they integrate the
//               B-splines of a target space S and, optionally, of an extra
//               space T. The rule types are:
//
//               1: Gauss-Legendre on every element,
//               2: points and weights free on every element,
//               3: the same reference points on every element, weights free
//                  on every element,
//               4: the same reference points and weights on every element.
//
//               The patch has a uniform or graded knot vector of degree p
//               with maximal continuity. The target space S is the space of
//               mass matrix integrands (V*V), stiffness matrix integrands
//               (V'*V'), or the smallest space containing both. The extra
//               space T is the target space of the FE space refined by the
//               factor -tref, optionally degree-elevated by -telev. With
//               -no-tfit, T only measures the error and does not affect the
//               rule.

#include "mfem.hpp"
#include <iostream>
#include <iomanip>

using namespace std;
using namespace mfem;

// Knot vector of degree p with ne elements of geometrically graded size
// (ratio grade between neighbors) and maximal continuity, on [0,1].
KnotVector MakeKnotVector(int p, int ne, real_t grade)
{
   Vector h(ne);
   real_t sum = 0.0;
   for (int e = 0; e < ne; ++e) { h(e) = std::pow(grade, e); sum += h(e); }
   h /= sum;
   Array<int> c(ne + 1);
   c = p - 1;
   c[0] = c[ne] = -1;
   return KnotVector(p, h, c);
}

SplineSpace1D MakeTarget(const SplineSpace1D &V, const string &target)
{
   const SplineSpace1D mass = V.Product(V);
   if (target == "mass") { return mass; }
   const SplineSpace1D dV = V.Derivative();
   const SplineSpace1D stiff = dV.Product(dV);
   if (target == "stiffness") { return stiff; }
   MFEM_VERIFY(target == "both", "Unknown target space: " << target);
   return mass.Union(stiff);
}

struct Result
{
   int nparam, dimS, dimT, iter;
   bool hard;
   real_t errS, errT, rmsT, minw;
};

Result Run(const KnotVector &kv, int type, int Q, const string &target,
           int tref, int telev, bool tfit, bool relative,
           IntegrationRule *ir = nullptr)
{
   const NURBSPatchRule1D::Type types[] =
   {
      NURBSPatchRule1D::Type::GAUSS, NURBSPatchRule1D::Type::FREE,
      NURBSPatchRule1D::Type::SHARED_POINTS,
      NURBSPatchRule1D::Type::SHARED_POINTS_WEIGHTS
   };
   MFEM_VERIFY(type >= 1 && type <= 4, "Invalid rule type");

   NURBSPatchRule1D rule(kv, types[type - 1], Q);
   const SplineSpace1D V(kv);
   const SplineSpace1D S = MakeTarget(V, target);
   rule.SetTargetSpace(S);
   int dimT = 0;
   SplineSpace1D T;
   const bool use_T = (tref > 1 || telev > 0);
   if (use_T)
   {
      // T is the target space of the refined FE space, with the same
      // continuity at the new knots, optionally degree-elevated.
      SplineSpace1D Vref = V;
      if (tref > 1) { Vref = V.UniformRefinement(tref); }
      T = MakeTarget(Vref, target);
      if (telev > 0) { T = T.DegreeElevate(telev); }
      if (tfit) { rule.SetExtraSpace(T); }
      dimT = T.Dimension();
   }
   rule.SetNorm(relative ? NURBSPatchRule1D::Norm::RELATIVE :
                NURBSPatchRule1D::Norm::ABSOLUTE);
   rule.Compute();

   if (ir)
   {
      for (int e = 0; e < rule.GetNE(); ++e)
      {
         IntegrationRule eir;
         rule.GetElementRule(e, eir);
         cout << "element " << e << ":";
         for (int q = 0; q < eir.GetNPoints(); ++q)
         {
            cout << "  (" << eir[q].x << ", " << eir[q].weight << ")";
         }
         cout << '\n';
      }
   }

   Result r;
   r.nparam = rule.GetNumParameters();
   r.dimS = S.Dimension();
   r.dimT = dimT;
   r.iter = rule.GetIterations();
   r.hard = rule.ExactOnS();
   r.errS = rule.ErrorS();
   r.errT = use_T ? rule.Error(T) : 0.0;
   r.rmsT = use_T ? rule.Error(T, true) : 0.0;
   r.minw = rule.MinWeight();
   return r;
}

void PrintHeader()
{
   cout << setw(3) << "p" << setw(6) << "type" << setw(4) << "Q"
        << setw(8) << "params" << setw(7) << "dim S" << setw(7) << "dim T"
        << setw(6) << "hard" << setw(13) << "error S" << setw(13) << "error T"
        << setw(13) << "rms T" << setw(13) << "min weight" << setw(6) << "iter"
        << '\n';
}

void PrintRow(int p, int type, int Q, const Result &r)
{
   cout << setw(3) << p << setw(6) << type << setw(4) << Q
        << setw(8) << r.nparam << setw(7) << r.dimS << setw(7) << r.dimT
        << setw(6) << (r.hard ? "yes" : "no") << scientific << setprecision(3)
        << setw(13) << r.errS << setw(13) << r.errT << setw(13) << r.rmsT
        << setw(13) << r.minw
        << defaultfloat << setw(6) << r.iter << '\n';
}

int main(int argc, char *argv[])
{
   int p = 2, ne = 16, type = 2, Q = 2;
   real_t grade = 1.0;
   const char *target = "mass";
   int tref = 0, telev = 0;
   bool relative = true;
   bool tfit = true;
   bool scan = false, print_rule = false;
   int pmin = 2, pmax = 5;

   OptionsParser args(argc, argv);
   args.AddOption(&p, "-p", "--degree", "Spline degree of the patch.");
   args.AddOption(&ne, "-ne", "--elements", "Number of elements.");
   args.AddOption(&grade, "-grade", "--grade",
                  "Ratio of neighboring element sizes (1: uniform).");
   args.AddOption(&type, "-type", "--type",
                  "Rule type: 1 Gauss, 2 free, 3 shared points, "
                  "4 shared points and weights.");
   args.AddOption(&Q, "-Q", "--points", "Points per element.");
   args.AddOption(&target, "-target", "--target",
                  "Target space S: mass, stiffness or both.");
   args.AddOption(&tref, "-tref", "--t-refine",
                  "Extra space T: refinement factor of V (0: none).");
   args.AddOption(&telev, "-telev", "--t-elevate",
                  "Extra space T: degree elevation of S (0: none).");
   args.AddOption(&tfit, "-tfit", "--t-fit", "-no-tfit", "--no-t-fit",
                  "Use T to determine the rule, or only report its error.");
   args.AddOption(&relative, "-rel", "--relative", "-abs", "--absolute",
                  "Measure errors relative to the B-spline integrals.");
   args.AddOption(&scan, "-scan", "--scan", "-no-scan", "--no-scan",
                  "Scan degrees pmin..pmax, all types and Q = 1..p+1.");
   args.AddOption(&pmin, "-pmin", "--pmin", "Smallest degree in a scan.");
   args.AddOption(&pmax, "-pmax", "--pmax", "Largest degree in a scan.");
   args.AddOption(&print_rule, "-print", "--print", "-no-print",
                  "--no-print", "Print the rule of every element.");
   args.Parse();
   if (!args.Good())
   {
      args.PrintUsage(cout);
      return 1;
   }
   args.PrintOptions(cout);

   PrintHeader();
   if (!scan)
   {
      const KnotVector kv = MakeKnotVector(p, ne, grade);
      IntegrationRule dummy;
      const Result r = Run(kv, type, Q, target, tref, telev, tfit, relative,
                           print_rule ? &dummy : nullptr);
      PrintRow(p, type, Q, r);
      return 0;
   }

   for (int pp = pmin; pp <= pmax; ++pp)
   {
      const KnotVector kv = MakeKnotVector(pp, ne, grade);
      for (int t = 1; t <= 4; ++t)
      {
         for (int q = 1; q <= pp + 1; ++q)
         {
            PrintRow(pp, t, q,
                     Run(kv, t, q, target, tref, telev, tfit, relative));
         }
      }
   }
   return 0;
}
