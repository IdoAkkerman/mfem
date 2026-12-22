//                    MFEM NURBS quadrature rule construction
//
// Compile with: make nurbs_quad_rules
//
// Sample runs:  nurbs_quad_rules -d 4 -r 1 -ne 16 -type 2 -Q 2
//               nurbs_quad_rules -d 6 -r 2 -ne 16 -type 2 -Q 3 -telev 2
//               nurbs_quad_rules -d 4 -r 1 -ne 16 -grade 1.2
//               nurbs_quad_rules -scan -dmin 2 -dmax 6 -ne 16
//
// Description:  This miniapp constructs 1D quadrature rules with a fixed
//               number of points per element, using the class
//               NURBSPatchRule1D, and reports how well they integrate the
//               B-splines of a target spline space S: splines of degree d on
//               ne elements of [0,1], with continuity C^r at the interior
//               element boundaries. The element sizes are uniform or
//               geometrically graded. The rule types are:
//
//               1: Gauss-Legendre on every element,
//               2: points and weights free on every element,
//               3: the same reference points on every element, weights free
//                  on every element,
//               4: the same reference points and weights on every element.
//
//               An extra space T, the space S with every element split into
//               -tref parts (continuity C^r at the new breakpoints) and/or
//               elevated by -telev degrees with the same continuity, can be
//               used to determine any remaining freedom of the rule, or only
//               to measure its error (-no-tfit).

#include "mfem.hpp"
#include <iostream>
#include <iomanip>

using namespace std;
using namespace mfem;

// Splines of degree d with continuity r on ne elements of [0,1], with sizes
// in geometric progression with ratio grade.
SplineSpace1D MakeSpace(int d, int r, int ne, real_t grade)
{
   Vector b(ne + 1);
   b(0) = 0.0;
   for (int e = 0; e < ne; ++e) { b(e + 1) = b(e) + std::pow(grade, e); }
   b /= b(ne);
   return SplineSpace1D::FromBreakpoints(d, b, r);
}

struct Result
{
   int nparam, dimS, dimT, iter;
   bool hard;
   real_t errS, errT, rmsT, minw;
};

Result Run(const SplineSpace1D &S, int r, int type, int Q, int tref,
           int telev, bool tfit, bool relative, bool print)
{
   const NURBSPatchRule1D::Type types[] =
   {
      NURBSPatchRule1D::Type::GAUSS, NURBSPatchRule1D::Type::FREE,
      NURBSPatchRule1D::Type::SHARED_POINTS,
      NURBSPatchRule1D::Type::SHARED_POINTS_WEIGHTS
   };
   MFEM_VERIFY(type >= 1 && type <= 4, "Invalid rule type");

   NURBSPatchRule1D rule(S, types[type - 1], Q);
   SplineSpace1D T;
   const bool has_T = (tref > 1 || telev > 0);
   if (has_T)
   {
      // Same continuity at the new breakpoints as at the old ones.
      T = (tref > 1) ? S.UniformRefinement(tref, r) : S;
      T = T.DegreeElevate(telev);
      if (tfit) { rule.SetExtraSpace(T); }
   }
   rule.SetNorm(relative ? NURBSPatchRule1D::Norm::RELATIVE :
                NURBSPatchRule1D::Norm::ABSOLUTE);
   rule.Compute();

   if (print)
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

   Result res;
   res.nparam = rule.GetNumParameters();
   res.dimS = S.Dimension();
   res.dimT = has_T ? T.Dimension() : 0;
   res.iter = rule.GetIterations();
   res.hard = rule.ExactOnS();
   res.errS = rule.ErrorS();
   res.errT = has_T ? rule.Error(T) : 0.0;
   res.rmsT = has_T ? rule.Error(T, true) : 0.0;
   res.minw = rule.MinWeight();
   return res;
}

void PrintHeader()
{
   cout << setw(3) << "d" << setw(3) << "r" << setw(6) << "type"
        << setw(4) << "Q" << setw(8) << "params" << setw(7) << "dim S"
        << setw(7) << "dim T" << setw(6) << "hard" << setw(13) << "error S"
        << setw(13) << "error T" << setw(13) << "rms T" << setw(13)
        << "min weight" << setw(6) << "iter" << '\n';
}

void PrintRow(int d, int r, int type, int Q, const Result &res)
{
   cout << setw(3) << d << setw(3) << r << setw(6) << type << setw(4) << Q
        << setw(8) << res.nparam << setw(7) << res.dimS << setw(7)
        << res.dimT << setw(6) << (res.hard ? "yes" : "no") << scientific
        << setprecision(3) << setw(13) << res.errS << setw(13) << res.errT
        << setw(13) << res.rmsT << setw(13) << res.minw << defaultfloat
        << setw(6) << res.iter << '\n';
}

int main(int argc, char *argv[])
{
   int d = 4, r = 1, ne = 16, type = 2, Q = 2;
   real_t grade = 1.0;
   int tref = 0, telev = 0;
   bool tfit = true, relative = true;
   bool scan = false, print_rule = false;
   int dmin = 2, dmax = 6;

   OptionsParser args(argc, argv);
   args.AddOption(&d, "-d", "--degree", "Degree of the target space S.");
   args.AddOption(&r, "-r", "--continuity",
                  "Continuity of S at the element boundaries.");
   args.AddOption(&ne, "-ne", "--elements", "Number of elements.");
   args.AddOption(&grade, "-grade", "--grade",
                  "Ratio of neighboring element sizes (1: uniform).");
   args.AddOption(&type, "-type", "--type",
                  "Rule type: 1 Gauss, 2 free, 3 shared points, "
                  "4 shared points and weights.");
   args.AddOption(&Q, "-Q", "--points", "Points per element.");
   args.AddOption(&tref, "-tref", "--t-refine",
                  "Extra space T: S with elements split in this many parts "
                  "(0: none).");
   args.AddOption(&telev, "-telev", "--t-elevate",
                  "Extra space T: elevate the degree by this much, with the "
                  "same continuity, so that every knot is repeated this many "
                  "times more.");
   args.AddOption(&tfit, "-tfit", "--t-fit", "-no-tfit", "--no-t-fit",
                  "Use T to determine the rule, or only report its error.");
   args.AddOption(&relative, "-rel", "--relative", "-abs", "--absolute",
                  "Measure errors relative to the B-spline integrals.");
   args.AddOption(&scan, "-scan", "--scan", "-no-scan", "--no-scan",
                  "Scan degrees dmin..dmax, continuities 0..d-1, all types "
                  "and Q up to the Gauss number of points.");
   args.AddOption(&dmin, "-dmin", "--dmin", "Smallest degree in a scan.");
   args.AddOption(&dmax, "-dmax", "--dmax", "Largest degree in a scan.");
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
      const SplineSpace1D S = MakeSpace(d, r, ne, grade);
      PrintRow(d, r, type, Q, Run(S, r, type, Q, tref, telev, tfit, relative,
                                  print_rule));
      return 0;
   }

   for (int dd = dmin; dd <= dmax; ++dd)
   {
      // Gauss with Q points is exact for degree 2Q-1.
      const int Qgauss = dd / 2 + 1;
      for (int rr = 0; rr < dd; ++rr)
      {
         const SplineSpace1D S = MakeSpace(dd, rr, ne, grade);
         for (int t = 1; t <= 4; ++t)
         {
            for (int q = 1; q <= Qgauss; ++q)
            {
               const Result res = Run(S, rr, t, q, tref, telev, tfit,
                                      relative, false);
               PrintRow(dd, rr, t, q, res);
            }
         }
      }
   }
   return 0;
}
