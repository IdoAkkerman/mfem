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

/** @file qf_shakib.h
    Pointwise physics of the space-time GLS method of Shakib, Hughes & Johan
    (CMAME 89, 1991) [S] and of its variable-set-general form by Hauke &
    Hughes (CMAME 153, 1998) [H].

    This header is the only implementation of the physics (rule G1 of
    reproductions-overview.md section 8). It is used by the CPU integrators
    (integrator.cpp, boundary.cpp) and is meant to be called by the libCEED
    QFunctions of the GPU job. It is plain C++: no MFEM classes, no
    allocation, no virtual calls, no exceptions, fixed-size arrays and only
    <math.h>. Templates are used for the forward-mode dual numbers.

    Space dimension 2, NV = 4 unknowns per point. The unknown vector Y is one
    of the variable sets of [H] section 5:
    - SHK_SET_V:   entropy variables, scaling of [S] (2.12)-(2.17), s0 = 0;
    - SHK_SET_U:   conservation variables rho(1, u, e);
    - SHK_SET_RHO: (rho, u1, u2, T);
    - SHK_SET_P:   (p, u1, u2, T).
    All coefficient matrices (A0, A_i, K_ij, their entropy-variable versions)
    are obtained by forward-mode automatic differentiation of U(Y), F_i(Y) and
    F^d_i(Y, grad Y); no matrix is transcribed from the papers (PLAN.md 1.2).

    Conventions at one quadrature point:
    - gY[c][j] = d Y_c / d x_j (physical gradient);
    - J[i][k] = d x_i / d xi_k with the MFEM reference element [0,1]^2. The
      papers use xi in [-1,1], so d xi_paper / dx = 2 J^{-1} (PLAN.md 2.1);
    - residual outputs are the coefficients of the test functions: for the
      test function N_a e_c the residual is
      w detJ (N_a rv[c] + sum_j dN_a/dx_j rg[c][j]).
      The residual is that of [S](4.23) divided by the slab length dt
      (constant-in-time slab = conservative backward-Euler step, PLAN.md 4.2).
    - the tangent is the derivative of (rv, rg) with respect to the 12 inputs
      (Y, gY); index 0..3 is Y (rv), index 4 + 2c + j is gY[c][j] (rg[c][j]).
*/

#ifndef MFEM_QF_SHAKIB_H
#define MFEM_QF_SHAKIB_H

#ifndef CEED_RUNNING_JIT_PASS
#include <math.h>
#endif

#ifndef CEED_QFUNCTION_HELPER
#define CEED_QFUNCTION_HELPER static inline
#endif

#define SHK_NV 4
#define SHK_DIM 2
#define SHK_NIN 12

enum { SHK_SET_V = 0, SHK_SET_U = 1, SHK_SET_RHO = 2, SHK_SET_P = 3 };
enum { SHK_EOS_IDEAL = 0, SHK_EOS_INC = 1 };
enum { SHK_MU_CONST = 0, SHK_MU_SUTHERLAND = 1 };
enum { SHK_TAU_NONE = 0, SHK_TAU_HM = 1, SHK_TAU_GEN = 2,
       SHK_TAU_INC = 3, SHK_TAU_INCDIAG = 4
     };
enum { SHK_DC_NONE = 0, SHK_DC_LIN = 1, SHK_DC_QUAD = 2, SHK_DC_HM = 3,
       SHK_DC_MIN = 4
     };

/// Physical and numerical parameters (plain struct, also a libCEED context).
typedef struct
{
   double t;          ///< time (set by the library)
   double dt;         ///< slab length (time step of the BE step)
   double gamma;      ///< ratio of specific heats
   double cv;         ///< specific heat at constant volume
   double Pr;         ///< Prandtl number
   double mu0;        ///< viscosity (const) or Sutherland coefficient
   double suth_S;     ///< Sutherland temperature (mu = mu0 T^1.5/(T + S))
   double lambda_fac; ///< lambda = lambda_fac*mu (Stokes: -2/3)
   double rho_inc;    ///< density of the incompressible EOS
   double dt_tau;     ///< time step in the tau time term (2/dt_tau)^2
   double cfl;        ///< local time stepping: target C_tau (<= 0: global dt)
   double dc_scale;   ///< factor on nu (1; [H] Fig. 26 uses 2)
   double tau_reg;    ///< relative eigenvalue floor in tau (stagnation)
   int set;           ///< variable set, SHK_SET_*
   int eos;           ///< SHK_EOS_*
   int mu_law;        ///< SHK_MU_*
   int tau;           ///< SHK_TAU_*
   int dc;            ///< SHK_DC_*
   int dc_zeroth;     ///< 1: [S] zeroth-order DC term (V.A0V, N A0V)
   int tau_time;      ///< 1: include (2/dt_tau)^2 in tau
   int jump;          ///< 1: include the slab jump (time) term
   int galerkin;      ///< 1: include the Galerkin terms (always 1 in runs)
   int ls;            ///< 1: include the least-squares term
} ShkParams;

/// Boundary data of one boundary attribute for the boundary integral.
typedef struct
{
   int no_shear;   ///< tangential viscous traction set to 0 (symmetry)
   int no_heat;    ///< normal heat flux set to 0 (symmetry, adiabatic)
   int no_visc;    ///< all viscous and heat terms set to 0 (Fig. 5.2.1)
   int sigma_n;    ///< 1: total normal stress p - tau_nn prescribed (S9)
   double sigma_val; ///< prescribed p - tau_nn
} ShkBdrData;

// ---------------------------------------------------------------------------
// Forward-mode dual numbers (nestable)
// ---------------------------------------------------------------------------
template <typename T> struct shk_dual { T v, d; };

CEED_QFUNCTION_HELPER double shk_val(double a) { return a; }
template <typename T>
CEED_QFUNCTION_HELPER double shk_val(const shk_dual<T> &a) { return shk_val(a.v); }

template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> shk_mk(const T &v, const T &d) { shk_dual<T> r; r.v = v; r.d = d; return r; }

template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator+(const shk_dual<T> &a, const shk_dual<T> &b)
{ return shk_mk<T>(a.v + b.v, a.d + b.d); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator-(const shk_dual<T> &a, const shk_dual<T> &b)
{ return shk_mk<T>(a.v - b.v, a.d - b.d); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator-(const shk_dual<T> &a) { return shk_mk<T>(-a.v, -a.d); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator*(const shk_dual<T> &a, const shk_dual<T> &b)
{ return shk_mk<T>(a.v*b.v, a.d*b.v + a.v*b.d); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator/(const shk_dual<T> &a, const shk_dual<T> &b)
{ T q = a.v/b.v; return shk_mk<T>(q, (a.d - q*b.d)/b.v); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator+(const shk_dual<T> &a, double b) { return shk_mk<T>(a.v + b, a.d); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator+(double b, const shk_dual<T> &a) { return shk_mk<T>(a.v + b, a.d); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator-(const shk_dual<T> &a, double b) { return shk_mk<T>(a.v - b, a.d); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator-(double b, const shk_dual<T> &a) { return shk_mk<T>(b - a.v, -a.d); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator*(const shk_dual<T> &a, double b) { return shk_mk<T>(a.v*b, a.d*b); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator*(double b, const shk_dual<T> &a) { return shk_mk<T>(a.v*b, a.d*b); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator/(const shk_dual<T> &a, double b) { return shk_mk<T>(a.v/b, a.d/b); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> operator/(double a, const shk_dual<T> &b)
{ T q = a/b.v; return shk_mk<T>(q, -q*b.d/b.v); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> &operator+=(shk_dual<T> &a, const shk_dual<T> &b) { a = a + b; return a; }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> &operator-=(shk_dual<T> &a, const shk_dual<T> &b) { a = a - b; return a; }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> &operator*=(shk_dual<T> &a, const shk_dual<T> &b) { a = a * b; return a; }

CEED_QFUNCTION_HELPER double shk_sqrt(double a) { return sqrt(a); }
CEED_QFUNCTION_HELPER double shk_exp(double a) { return exp(a); }
CEED_QFUNCTION_HELPER double shk_log(double a) { return log(a); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> shk_sqrt(const shk_dual<T> &a)
{ T r = shk_sqrt(a.v); return shk_mk<T>(r, a.d/(2.0*r)); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> shk_exp(const shk_dual<T> &a)
{ T r = shk_exp(a.v); return shk_mk<T>(r, a.d*r); }
template <typename T> CEED_QFUNCTION_HELPER
shk_dual<T> shk_log(const shk_dual<T> &a)
{ return shk_mk<T>(shk_log(a.v), a.d/a.v); }

/// Seed a value with a derivative (inner dual)
template <typename S> CEED_QFUNCTION_HELPER
shk_dual<S> shk_seed(const S &v, double d)
{ shk_dual<S> r; r.v = v; r.d = v*0.0 + d; return r; }

/// Constant of type S
template <typename S> CEED_QFUNCTION_HELPER S shk_const(const S &like, double c)
{ return like*0.0 + c; }

/// sqrt with a zero derivative at 0 (avoids inf*0)
template <typename S> CEED_QFUNCTION_HELPER S shk_safe_sqrt(const S &a)
{
   if (shk_val(a) <= 1e-300) { return a*0.0; }
   return shk_sqrt(a);
}

// ---------------------------------------------------------------------------
// Thermodynamics and variable sets
// ---------------------------------------------------------------------------

/// Primitive state at a point.
template <typename S> struct ShkPrim { S rho, u[2], T, p; };

/// Viscosity law, [S] sections 5-6.
template <typename S> CEED_QFUNCTION_HELPER
S shk_mu(const ShkParams *P, const S &T)
{
   if (P->mu_law == SHK_MU_SUTHERLAND)
   {
      return P->mu0*T*shk_sqrt(T)/(T + P->suth_S);
   }
   return shk_const(T, P->mu0);
}

CEED_QFUNCTION_HELPER double shk_cp(const ShkParams *P)
{ return (P->eos == SHK_EOS_INC) ? P->cv : P->gamma*P->cv; }

/// Primitive state from entropy variables ([S] (2.18)-(2.20), or [H] (3)
/// for the incompressible EOS), independent of the variable set.
template <typename S> CEED_QFUNCTION_HELPER
void shk_prim_from_V(const ShkParams *P, const S V[4], ShkPrim<S> &q)
{
   const double g = P->gamma, cv = P->cv;
   S iota = -1.0/V[3];               // c_v T
   q.T = iota/cv;
   q.u[0] = -V[1]/V[3];
   q.u[1] = -V[2]/V[3];
   if (P->eos == SHK_EOS_INC)
   {
      // V1 = (mu~ - |u|^2/2)/(cv T), mu~ = cv T + p/rho - cv T ln T
      S uu = q.u[0]*q.u[0] + q.u[1]*q.u[1];
      S mut = iota*V[0] + 0.5*uu;
      q.rho = shk_const(V[0], P->rho_inc);
      q.p = q.rho*(mut - iota + iota*shk_log(q.T));
      return;
   }
   S s = g - V[0] + (V[1]*V[1] + V[2]*V[2])/(2.0*V[3]);
   S lrhoi = (log(g - 1.0) - g*shk_log(-V[3]) - s)/(g - 1.0);
   S rhoi = shk_exp(lrhoi);
   q.rho = rhoi/iota;
   q.p = (g - 1.0)*rhoi;
}

/// Primitive state from the unknowns Y of the selected variable set.
template <typename S> CEED_QFUNCTION_HELPER
void shk_prim(const ShkParams *P, const S Y[4], ShkPrim<S> &q)
{
   const double R = (P->gamma - 1.0)*P->cv;
   switch (P->set)
   {
      case SHK_SET_V:
         shk_prim_from_V(P, Y, q);
         break;
      case SHK_SET_U:
      {
         q.rho = Y[0];
         q.u[0] = Y[1]/Y[0];
         q.u[1] = Y[2]/Y[0];
         S rhoi = Y[3] - 0.5*(Y[1]*q.u[0] + Y[2]*q.u[1]);
         q.T = rhoi/(Y[0]*P->cv);
         q.p = (P->gamma - 1.0)*rhoi;
         break;
      }
      case SHK_SET_RHO:
         q.rho = Y[0]; q.u[0] = Y[1]; q.u[1] = Y[2]; q.T = Y[3];
         q.p = (P->eos == SHK_EOS_INC) ? Y[0]*0.0 : Y[0]*R*Y[3];
         break;
      default: // SHK_SET_P
         q.p = Y[0]; q.u[0] = Y[1]; q.u[1] = Y[2]; q.T = Y[3];
         q.rho = (P->eos == SHK_EOS_INC) ? shk_const(Y[0], P->rho_inc)
                 : Y[0]/(R*Y[3]);
         break;
   }
}

/// Unknowns Y of the selected set from a primitive state (inverse of
/// shk_prim(); used for initial and boundary data).
template <typename S> CEED_QFUNCTION_HELPER
void shk_Y_from_prim(const ShkParams *P, const ShkPrim<S> &q, S Y[4]);

/// Entropy variables from a primitive state ([S] (2.15), [H] (3)).
template <typename S> CEED_QFUNCTION_HELPER
void shk_V(const ShkParams *P, const ShkPrim<S> &q, S V[4])
{
   const double g = P->gamma, cv = P->cv;
   S iota = cv*q.T;
   S uu = q.u[0]*q.u[0] + q.u[1]*q.u[1];
   if (P->eos == SHK_EOS_INC)
   {
      S mut = iota + q.p/q.rho - iota*shk_log(q.T);
      V[0] = (mut - 0.5*uu)/iota;
   }
   else
   {
      S s = shk_log(q.p) - g*shk_log(q.rho);
      V[0] = g - s - 0.5*uu/iota;
   }
   V[1] = q.u[0]/iota;
   V[2] = q.u[1]/iota;
   V[3] = -1.0/iota;
}

template <typename S> CEED_QFUNCTION_HELPER
void shk_Y_from_prim(const ShkParams *P, const ShkPrim<S> &q, S Y[4])
{
   switch (P->set)
   {
      case SHK_SET_V: shk_V(P, q, Y); break;
      case SHK_SET_U:
      {
         S e = P->cv*q.T + 0.5*(q.u[0]*q.u[0] + q.u[1]*q.u[1]);
         Y[0] = q.rho; Y[1] = q.rho*q.u[0]; Y[2] = q.rho*q.u[1];
         Y[3] = q.rho*e;
         break;
      }
      case SHK_SET_RHO:
         Y[0] = q.rho; Y[1] = q.u[0]; Y[2] = q.u[1]; Y[3] = q.T; break;
      default:
         Y[0] = q.p; Y[1] = q.u[0]; Y[2] = q.u[1]; Y[3] = q.T; break;
   }
}

/// Conservation variables U = rho(1, u, e), [S] (2.2).
template <typename S> CEED_QFUNCTION_HELPER
void shk_U(const ShkParams *P, const ShkPrim<S> &q, S U[4])
{
   S e = P->cv*q.T + 0.5*(q.u[0]*q.u[0] + q.u[1]*q.u[1]);
   U[0] = q.rho;
   U[1] = q.rho*q.u[0];
   U[2] = q.rho*q.u[1];
   U[3] = q.rho*e;
}

/// Euler flux F_i, [S] (2.3).
template <typename S> CEED_QFUNCTION_HELPER
void shk_F(const ShkParams *P, const ShkPrim<S> &q, int i, S F[4])
{
   S e = P->cv*q.T + 0.5*(q.u[0]*q.u[0] + q.u[1]*q.u[1]);
   S m = q.rho*q.u[i];
   F[0] = m;
   F[1] = m*q.u[0] + (i == 0 ? q.p : q.p*0.0);
   F[2] = m*q.u[1] + (i == 1 ? q.p : q.p*0.0);
   F[3] = m*e + q.p*q.u[i];
}

/// Viscous stress tau_ij and heat flux q_i from the primitive gradients
/// (gq[k][j]: derivative of (rho,u1,u2,T,p)[k] wrt x_j), [S] (2.6)-(2.9).
template <typename S> CEED_QFUNCTION_HELPER
void shk_stress(const ShkParams *P, const ShkPrim<S> &q,
                const S gu[2][2], const S gT[2], S tau[2][2], S hq[2])
{
   S mu = shk_mu(P, q.T);
   S lam = P->lambda_fac*mu;
   S kap = shk_cp(P)*mu/P->Pr;
   S div = gu[0][0] + gu[1][1];
   for (int i = 0; i < 2; i++)
   {
      for (int j = 0; j < 2; j++)
      {
         tau[i][j] = mu*(gu[i][j] + gu[j][i]);
      }
      tau[i][i] = tau[i][i] + lam*div;
      hq[i] = -kap*gT[i];
   }
}

/// Diffusive flux F^d_i, [S] (2.4).
template <typename S> CEED_QFUNCTION_HELPER
void shk_Fd(const ShkParams *P, const ShkPrim<S> &q,
            const S gu[2][2], const S gT[2], int i, S Fd[4])
{
   S tau[2][2], hq[2];
   shk_stress(P, q, gu, gT, tau, hq);
   Fd[0] = q.T*0.0;
   Fd[1] = tau[0][i];
   Fd[2] = tau[1][i];
   Fd[3] = tau[i][0]*q.u[0] + tau[i][1]*q.u[1] - hq[i];
}

/// Sound speed
template <typename S> CEED_QFUNCTION_HELPER
S shk_sound(const ShkParams *P, const ShkPrim<S> &q)
{
   return shk_sqrt(P->gamma*q.p/q.rho);
}

// ---------------------------------------------------------------------------
// Small dense linear algebra (4x4)
// ---------------------------------------------------------------------------

/// Cholesky factor L (lower) of SPD A; returns 0 on failure.
template <typename S> CEED_QFUNCTION_HELPER
int shk_chol4(const S A[4][4], S L[4][4])
{
   for (int i = 0; i < 4; i++)
   {
      for (int j = 0; j < 4; j++) { L[i][j] = A[0][0]*0.0; }
   }
   for (int j = 0; j < 4; j++)
   {
      S s = A[j][j];
      for (int k = 0; k < j; k++) { s -= L[j][k]*L[j][k]; }
      if (!(shk_val(s) > 0.0)) { return 0; }
      L[j][j] = shk_sqrt(s);
      for (int i = j + 1; i < 4; i++)
      {
         S t = A[i][j];
         for (int k = 0; k < j; k++) { t -= L[i][k]*L[j][k]; }
         L[i][j] = t/L[j][j];
      }
   }
   return 1;
}

/// Inverse of a lower triangular 4x4 matrix
template <typename S> CEED_QFUNCTION_HELPER
void shk_trinv4(const S L[4][4], S Li[4][4])
{
   for (int i = 0; i < 4; i++)
   {
      for (int j = 0; j < 4; j++) { Li[i][j] = L[0][0]*0.0; }
   }
   for (int j = 0; j < 4; j++)
   {
      Li[j][j] = 1.0/L[j][j];
      for (int i = j + 1; i < 4; i++)
      {
         S s = L[0][0]*0.0;
         for (int k = j; k < i; k++) { s -= L[i][k]*Li[k][j]; }
         Li[i][j] = s/L[i][i];
      }
   }
}

/// Solve A x = b (n x n, n <= 4) with partial pivoting; returns 0 if singular
template <typename S> CEED_QFUNCTION_HELPER
int shk_solve(int n, const S A_[4][4], const S b_[4], S x[4])
{
   S A[4][4], b[4];
   for (int i = 0; i < n; i++)
   {
      b[i] = b_[i];
      for (int j = 0; j < n; j++) { A[i][j] = A_[i][j]; }
   }
   for (int k = 0; k < n; k++)
   {
      int p = k;
      for (int i = k + 1; i < n; i++)
      {
         if (fabs(shk_val(A[i][k])) > fabs(shk_val(A[p][k]))) { p = i; }
      }
      if (shk_val(A[p][k]) == 0.0) { return 0; }
      if (p != k)
      {
         for (int j = 0; j < n; j++) { S t = A[k][j]; A[k][j] = A[p][j]; A[p][j] = t; }
         S t = b[k]; b[k] = b[p]; b[p] = t;
      }
      for (int i = k + 1; i < n; i++)
      {
         S f = A[i][k]/A[k][k];
         for (int j = k; j < n; j++) { A[i][j] -= f*A[k][j]; }
         b[i] -= f*b[k];
      }
   }
   for (int i = n - 1; i >= 0; i--)
   {
      S s = b[i];
      for (int j = i + 1; j < n; j++) { s -= A[i][j]*x[j]; }
      x[i] = s/A[i][i];
   }
   return 1;
}

/// Symmetric eigen-decomposition A = Q diag(lam) Q^T (cyclic Jacobi).
CEED_QFUNCTION_HELPER
void shk_symeig4_val(const double A_[4][4], double lam[4], double Q[4][4])
{
   double A[4][4];
   for (int i = 0; i < 4; i++)
   {
      for (int j = 0; j < 4; j++) { A[i][j] = A_[i][j]; Q[i][j] = (i == j); }
   }
   for (int sweep = 0; sweep < 50; sweep++)
   {
      double off = 0.0, nrm = 0.0;
      for (int i = 0; i < 4; i++)
      {
         for (int j = 0; j < 4; j++)
         {
            nrm += A[i][j]*A[i][j];
            if (i != j) { off += A[i][j]*A[i][j]; }
         }
      }
      if (off <= 1e-32*nrm || off == 0.0) { break; }
      for (int p = 0; p < 3; p++)
      {
         for (int r = p + 1; r < 4; r++)
         {
            if (A[p][r] == 0.0) { continue; }
            double th = 0.5*(A[r][r] - A[p][p])/A[p][r];
            double t = (th >= 0 ? 1.0 : -1.0)/(fabs(th) + sqrt(th*th + 1.0));
            double c = 1.0/sqrt(t*t + 1.0), s = t*c;
            for (int k = 0; k < 4; k++)
            {
               double akp = A[k][p], akr = A[k][r];
               A[k][p] = c*akp - s*akr;
               A[k][r] = s*akp + c*akr;
            }
            for (int k = 0; k < 4; k++)
            {
               double apk = A[p][k], ark = A[r][k];
               A[p][k] = c*apk - s*ark;
               A[r][k] = s*apk + c*ark;
            }
            for (int k = 0; k < 4; k++)
            {
               double qkp = Q[k][p], qkr = Q[k][r];
               Q[k][p] = c*qkp - s*qkr;
               Q[k][r] = s*qkp + c*qkr;
            }
         }
      }
   }
   for (int i = 0; i < 4; i++) { lam[i] = A[i][i]; }
}

/// Rotate eigenvectors inside (nearly) degenerate pairs so that they
/// diagonalize the symmetric matrix B (in the eigenvector basis: Q^T B Q).
/// This makes the per-mode diffusion correction of tau well defined.
CEED_QFUNCTION_HELPER
void shk_eig_split(const double lam[4], double Q[4][4], const double B[4][4],
                   double rtol)
{
   double lmax = 0.0;
   for (int i = 0; i < 4; i++) { lmax = fmax(lmax, fabs(lam[i])); }
   for (int sweep = 0; sweep < 3; sweep++)
   {
      for (int p = 0; p < 3; p++)
      {
         for (int r = p + 1; r < 4; r++)
         {
            if (fabs(lam[p] - lam[r]) > rtol*lmax) { continue; }
            // 2x2 block of Q^T B Q
            double bpp = 0, brr = 0, bpr = 0;
            for (int i = 0; i < 4; i++)
            {
               for (int j = 0; j < 4; j++)
               {
                  bpp += Q[i][p]*B[i][j]*Q[j][p];
                  brr += Q[i][r]*B[i][j]*Q[j][r];
                  bpr += Q[i][p]*B[i][j]*Q[j][r];
               }
            }
            if (fabs(bpr) <= 1e-14*(fabs(bpp) + fabs(brr)) || bpr == 0.0)
            { continue; }
            double th = 0.5*(brr - bpp)/bpr;
            double t = (th >= 0 ? 1.0 : -1.0)/(fabs(th) + sqrt(th*th + 1.0));
            double c = 1.0/sqrt(t*t + 1.0), s = t*c;
            for (int k = 0; k < 4; k++)
            {
               double qkp = Q[k][p], qkr = Q[k][r];
               Q[k][p] = c*qkp - s*qkr;
               Q[k][r] = s*qkp + c*qkr;
            }
         }
      }
   }
}

/// Eigen-decomposition, value version (B: tie-break matrix, may be NULL).
CEED_QFUNCTION_HELPER
void shk_symeig4(const double A[4][4], const double B[4][4],
                 double lam[4], double Q[4][4])
{
   shk_symeig4_val(A, lam, Q);
   if (B) { shk_eig_split(lam, Q, B, 1e-8); }
}

/** Eigen-decomposition, dual version: the derivative follows from
    first-order perturbation theory. Inside (nearly) degenerate clusters the
    rotation of the eigenvectors is not differentiated (its derivative is
    set to zero); this is exact for functions of A alone (e.g. the inviscid
    tau) and an approximation of the tangent otherwise. */
CEED_QFUNCTION_HELPER
void shk_symeig4(const shk_dual<double> A[4][4], const double B[4][4],
                 shk_dual<double> lam[4], shk_dual<double> Q[4][4])
{
   double Av[4][4], Ad[4][4], lv[4], Qv[4][4];
   for (int i = 0; i < 4; i++)
   {
      for (int j = 0; j < 4; j++) { Av[i][j] = A[i][j].v; Ad[i][j] = A[i][j].d; }
   }
   shk_symeig4(Av, B, lv, Qv);
   double lmax = 0.0;
   for (int i = 0; i < 4; i++) { lmax = fmax(lmax, fabs(lv[i])); }
   double C[4][4]; // Q^T Ad Q
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++)
      {
         double s = 0.0;
         for (int i = 0; i < 4; i++)
         {
            for (int j = 0; j < 4; j++) { s += Qv[i][a]*Ad[i][j]*Qv[j][b]; }
         }
         C[a][b] = s;
      }
   }
   for (int a = 0; a < 4; a++)
   {
      lam[a].v = lv[a];
      lam[a].d = C[a][a];
   }
   for (int i = 0; i < 4; i++)
   {
      for (int a = 0; a < 4; a++)
      {
         double d = 0.0;
         for (int b = 0; b < 4; b++)
         {
            if (b == a) { continue; }
            double gap = lv[a] - lv[b];
            if (fabs(gap) <= 1e-8*lmax) { continue; }
            d += Qv[i][b]*C[b][a]/gap;
         }
         Q[i][a].v = Qv[i][a];
         Q[i][a].d = d;
      }
   }
}

// ---------------------------------------------------------------------------
// Point data shared by the volume terms
// ---------------------------------------------------------------------------

/// Derived quantities at a point, see shk_point_eval().
template <typename S> struct ShkPoint
{
   ShkPrim<S> q;     ///< primitive state
   S gu[2][2], gT[2];///< physical gradients of u and T
   S U[4];           ///< conservation variables
   S F[2][4];        ///< Euler fluxes
   S Fd[2][4];       ///< diffusive fluxes
   S R[4];           ///< low-order strong residual sum_i A_i Y_,i [S](4.10)
   S Ux[2][4];       ///< U_,j = A0 Y_,j
   S Vx[2][4];       ///< V_,j
   S V[4];           ///< entropy variables
   S At0[4][4];      ///< entropy-variable A0~ = U_,V
   S At[2][4][4];    ///< entropy-variable A~_i = F_i,V
   S Kg[4][4];       ///< sum_kl g_kl K~_kl (g_kl = xi_j,k xi_j,l, paper xi)
};

/// Paper metric data from the MFEM Jacobian J = dx/dxi (xi in [0,1]^2).
typedef struct
{
   double xix[2][2];  ///< d xi_paper_i / d x_j = 2 J^{-1}
   double gup[2][2];  ///< g^{jl} = x_j,xi_k x_l,xi_k (paper) = J J^T/4
   double gdn[2][2];  ///< g_kl = xi_j,k xi_j,l (paper) = 4 J^{-T} J^{-1}
   double hmin;       ///< smallest element length (physical)
} ShkGeom;

CEED_QFUNCTION_HELPER void shk_geom(const double J[2][2], ShkGeom *G)
{
   double det = J[0][0]*J[1][1] - J[0][1]*J[1][0];
   double Ji[2][2] = {{ J[1][1]/det, -J[0][1]/det}, {-J[1][0]/det, J[0][0]/det}};
   for (int i = 0; i < 2; i++)
   {
      for (int j = 0; j < 2; j++)
      {
         G->xix[i][j] = 2.0*Ji[i][j];
         double s = 0.0, t = 0.0;
         for (int k = 0; k < 2; k++)
         {
            s += J[i][k]*J[j][k];
            t += Ji[k][i]*Ji[k][j];
         }
         G->gup[i][j] = 0.25*s;
         G->gdn[i][j] = 4.0*t;
      }
   }
   // largest eigenvalue of Ji^T Ji = 1/hmin^2
   double a = 0.25*G->gdn[0][0], b = 0.25*G->gdn[0][1], c = 0.25*G->gdn[1][1];
   double lmax = 0.5*(a + c) + sqrt(0.25*(a - c)*(a - c) + b*b);
   G->hmin = 1.0/sqrt(lmax);
}

/// Evaluate all point quantities that do not involve tau.
template <typename S> CEED_QFUNCTION_HELPER
void shk_point_eval(const ShkParams *P, const ShkGeom *G, const S Y[4],
                    const S gY[4][2], ShkPoint<S> &pt)
{
   typedef shk_dual<S> D;
   shk_prim(P, Y, pt.q);
   shk_U(P, pt.q, pt.U);
   shk_V(P, pt.q, pt.V);
   for (int c = 0; c < 4; c++) { pt.R[c] = Y[0]*0.0; }
   // Directional derivatives along Y_,j
   for (int j = 0; j < 2; j++)
   {
      D Yd[4];
      for (int c = 0; c < 4; c++) { Yd[c] = shk_mk<S>(Y[c], gY[c][j]); }
      ShkPrim<D> qd;
      shk_prim(P, Yd, qd);
      pt.gu[0][j] = qd.u[0].d;
      pt.gu[1][j] = qd.u[1].d;
      pt.gT[j] = qd.T.d;
      D Ud[4], Fd_[4], Vd[4];
      shk_U(P, qd, Ud);
      shk_F(P, qd, j, Fd_);
      shk_V(P, qd, Vd);
      for (int c = 0; c < 4; c++)
      {
         pt.Ux[j][c] = Ud[c].d;
         pt.Vx[j][c] = Vd[c].d;
         pt.R[c] += Fd_[c].d;
      }
   }
   for (int i = 0; i < 2; i++)
   {
      shk_F(P, pt.q, i, pt.F[i]);
      shk_Fd(P, pt.q, pt.gu, pt.gT, i, pt.Fd[i]);
   }
}

/// Entropy-variable matrices A0~, A~_i and K~_g at the point (ideal gas or
/// incompressible; for the incompressible EOS A0~ is singular).
template <typename S> CEED_QFUNCTION_HELPER
void shk_point_matrices(const ShkParams *P, const ShkGeom *G, ShkPoint<S> &pt)
{
   typedef shk_dual<S> D;
   for (int k = 0; k < 4; k++)
   {
      D Vd[4];
      for (int c = 0; c < 4; c++) { Vd[c] = shk_seed(pt.V[c], c == k ? 1.0 : 0.0); }
      ShkPrim<D> qd;
      shk_prim_from_V(P, Vd, qd);
      D Ud[4], F0[4], F1[4];
      shk_U(P, qd, Ud);
      shk_F(P, qd, 0, F0);
      shk_F(P, qd, 1, F1);
      for (int c = 0; c < 4; c++)
      {
         pt.At0[c][k] = Ud[c].d;
         pt.At[0][c][k] = F0[c].d;
         pt.At[1][c][k] = F1[c].d;
      }
      // K~_g e_k = sum_i F^d_i(grad V: V_,l = g_il e_k)
      S du[2] = { qd.u[0].d, qd.u[1].d }, dT = qd.T.d;
      for (int c = 0; c < 4; c++) { pt.Kg[c][k] = pt.V[0]*0.0; }
      for (int i = 0; i < 2; i++)
      {
         S gu[2][2], gT[2], Fd[4];
         for (int l = 0; l < 2; l++)
         {
            gu[0][l] = G->gdn[i][l]*du[0];
            gu[1][l] = G->gdn[i][l]*du[1];
            gT[l] = G->gdn[i][l]*dT;
         }
         shk_Fd(P, pt.q, gu, gT, i, Fd);
         for (int c = 0; c < 4; c++) { pt.Kg[c][k] += Fd[c]; }
      }
   }
}

// ---------------------------------------------------------------------------
// tau: Hughes-Mallet design with alpha_sn = 0, [S] (3.36)-(3.45)
// ---------------------------------------------------------------------------

/// Diffusion correction tau_i = tau_adv*xi~(alpha), alpha = 1/(tau_adv sigma),
/// xi~(alpha) = coth(alpha) - 1/alpha, [S] (3.40)-(3.42).
template <typename S> CEED_QFUNCTION_HELPER
S shk_tau_corr(const S &tadv, const S &sigma)
{
   S beta = tadv*sigma;  // 1/alpha
   double b = shk_val(beta);
   if (b <= 0.0) { return tadv; }
   if (b < 0.025) { return tadv*(1.0 - beta); }
   if (b > 40.0)
   {
      S ib2 = 1.0/(beta*beta);
      return tadv*(1.0/(3.0*beta))*(1.0 - ib2/15.0);
   }
   S x = 1.0/beta;
   S e2 = shk_exp(-2.0*x);
   S coth = (1.0 + e2)/(1.0 - e2);
   return tadv*(coth - beta);
}

/** Entropy-variable tau~ ([S] (3.36)-(3.45) with the streamline coordinates
    and alpha_sn = 0). The time term (2/dt_tau)^2 is included if
    P->tau_time. Returns 0 if A0~ is not SPD. */
template <typename S> CEED_QFUNCTION_HELPER
int shk_tau_hm(const ShkParams *P, const ShkGeom *G, const ShkPoint<S> &pt,
               S tau[4][4])
{
   const int d = 2;
   S L[4][4], Li[4][4];
   if (!shk_chol4(pt.At0, L)) { return 0; }
   shk_trinv4(L, Li);
   // streamline direction s (global x where u = 0) and normal n
   double uv0 = shk_val(pt.q.u[0]), uv1 = shk_val(pt.q.u[1]);
   double un = sqrt(uv0*uv0 + uv1*uv1);
   double cref = shk_val(shk_sound(P, pt.q));
   S sdir[2], ndir[2];
   if (un > 1e-12*cref)
   {
      S umag = shk_sqrt(pt.q.u[0]*pt.q.u[0] + pt.q.u[1]*pt.q.u[1]);
      sdir[0] = pt.q.u[0]/umag; sdir[1] = pt.q.u[1]/umag;
   }
   else
   {
      sdir[0] = shk_const(pt.q.T, 1.0); sdir[1] = shk_const(pt.q.T, 0.0);
   }
   ndir[0] = -sdir[1]; ndir[1] = sdir[0];
   // alpha_ss, alpha_nn  [S](3.45)
   S ass = pt.q.T*0.0, ann = pt.q.T*0.0;
   for (int i = 0; i < 2; i++)
   {
      S xs = G->xix[i][0]*sdir[0] + G->xix[i][1]*sdir[1];
      S xn = G->xix[i][0]*ndir[0] + G->xix[i][1]*ndir[1];
      ass += xs*xs; ann += xn*xn;
   }
   // B_s = L^{-1} A~_s L^{-T}, B_n likewise
   S As[4][4], An[4][4], Bs[4][4], Bn[4][4], T1[4][4];
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++)
      {
         As[a][b] = sdir[0]*pt.At[0][a][b] + sdir[1]*pt.At[1][a][b];
         An[a][b] = ndir[0]*pt.At[0][a][b] + ndir[1]*pt.At[1][a][b];
      }
   }
   for (int pass = 0; pass < 2; pass++)
   {
      S (*A)[4] = pass == 0 ? As : An;
      S (*B)[4] = pass == 0 ? Bs : Bn;
      for (int a = 0; a < 4; a++)
      {
         for (int b = 0; b < 4; b++)
         {
            S s = pt.q.T*0.0;
            for (int k = 0; k <= a; k++) { s += Li[a][k]*A[k][b]; }
            T1[a][b] = s;
         }
      }
      for (int a = 0; a < 4; a++)
      {
         for (int b = 0; b < 4; b++)
         {
            S s = pt.q.T*0.0;
            for (int k = 0; k <= b; k++) { s += T1[a][k]*Li[b][k]; }
            B[a][b] = s;
         }
      }
   }
   // M = c0 I + ass Bs^2 + ann Bn^2  (symmetric)
   double c0 = P->tau_time ? 4.0/(P->dt_tau*P->dt_tau) : 0.0;
   S M[4][4];
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++)
      {
         S s = pt.q.T*0.0, t = pt.q.T*0.0;
         for (int k = 0; k < 4; k++) { s += Bs[a][k]*Bs[k][b]; t += Bn[a][k]*Bn[k][b]; }
         M[a][b] = ass*s + ann*t + (a == b ? c0 : 0.0);
      }
   }
   for (int a = 0; a < 4; a++)
   {
      for (int b = a + 1; b < 4; b++)
      {
         S avg = 0.5*(M[a][b] + M[b][a]);
         M[a][b] = avg; M[b][a] = avg;
      }
   }
   // Sigma^ = L^{-1} K~_g L^{-T} (tie-break and sigma_i)
   S Sg[4][4];
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++)
      {
         S s = pt.q.T*0.0;
         for (int k = 0; k <= a; k++) { s += Li[a][k]*pt.Kg[k][b]; }
         T1[a][b] = s;
      }
   }
   double Sgv[4][4];
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++)
      {
         S s = pt.q.T*0.0;
         for (int k = 0; k <= b; k++) { s += T1[a][k]*Li[b][k]; }
         Sg[a][b] = s;
      }
   }
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++) { Sgv[a][b] = 0.5*shk_val(Sg[a][b] + Sg[b][a]); }
   }
   S lam[4], Q[4][4];
   shk_symeig4(M, Sgv, lam, Q);
   double lmax = 0.0;
   for (int a = 0; a < 4; a++) { lmax = fmax(lmax, shk_val(lam[a])); }
   const double lfloor = P->tau_reg*lmax;
   for (int a = 0; a < 4; a++)
   {
      for (int b = 0; b < 4; b++) { tau[a][b] = pt.q.T*0.0; }
   }
   for (int i = 0; i < 4; i++)
   {
      S li = lam[i];
      if (shk_val(li) < lfloor) { li = shk_const(li, lfloor); }
      S tadv = 1.0/shk_sqrt(li);
      // sigma_i = (1/d) q_i^T Sigma^ q_i  (Phi_i = L^{-T} q_i)
      S sig = pt.q.T*0.0;
      for (int a = 0; a < 4; a++)
      {
         for (int b = 0; b < 4; b++) { sig += Q[a][i]*Sg[a][b]*Q[b][i]; }
      }
      sig = sig/(double)d;
      S ti = shk_tau_corr(tadv, sig);
      // Phi_i = L^{-T} q_i
      S phi[4];
      for (int a = 0; a < 4; a++)
      {
         S s = pt.q.T*0.0;
         for (int k = a; k < 4; k++) { s += Li[k][a]*Q[k][i]; }
         phi[a] = s;
      }
      for (int a = 0; a < 4; a++)
      {
         for (int b = 0; b < 4; b++) { tau[a][b] += ti*phi[a]*phi[b]; }
      }
   }
   return 1;
}

// ---------------------------------------------------------------------------
// 1D advection-diffusion model tau's, [S] (3.51)-(3.59) (case S1)
// ---------------------------------------------------------------------------
enum { SHK_TAU1D_ZERO = 0, SHK_TAU1D_OPT = 1, SHK_TAU1D_ADV = 2,
       SHK_TAU1D_GEN = 3, SHK_TAU1D_MOD = 4
     };

/// tau of the 1D model problem a u' - kappa u'' = 0 on an element of size h
CEED_QFUNCTION_HELPER double shk_tau1d(int type, double a, double kap, double h)
{
   const double aa = fabs(a), alpha = h*aa/(2.0*kap);
   switch (type)
   {
      case SHK_TAU1D_OPT:
         return h/(2.0*aa)*(alpha > 1e-3 ? 1.0/tanh(alpha) - 1.0/alpha
                            : alpha/3.0 - alpha*alpha*alpha/45.0);
      case SHK_TAU1D_ADV: return h/(2.0*aa);
      case SHK_TAU1D_GEN:
         return 1.0/sqrt(pow(2.0*aa/h, 2) + pow(4.0*kap/(h*h), 2));
      case SHK_TAU1D_MOD:
         return 1.0/sqrt(pow(2.0*aa/h, 2) + 9.0*pow(4.0*kap/(h*h), 2));
      default: return 0.0;
   }
}

// ---------------------------------------------------------------------------
// Residual of the constant-in-time slab, [S](4.23)/dt and [H](14)
// ---------------------------------------------------------------------------

/// Optional diagnostics of shk_residual()
typedef struct { double nu; double dtloc; double tau00; } ShkDiag;

/// Local time step from the algorithmic Courant number, [S](4.33)-(4.34),
/// evaluated at the old state (so it does not enter the tangent).
CEED_QFUNCTION_HELPER
double shk_local_dt(const ShkParams *P, const ShkGeom *G, const double Yold[4])
{
   if (P->cfl <= 0.0) { return P->dt; }
   ShkPrim<double> q;
   shk_prim(P, Yold, q);
   double c = (P->eos == SHK_EOS_INC) ? 0.0 : shk_sound(P, q);
   double uu = q.u[0]*q.u[0] + q.u[1]*q.u[1];
   double ut = sqrt(uu + 1.5*c*c + c*sqrt(16.0*uu + c*c));
   double mu = shk_mu(P, q.T);
   double kap = shk_cp(P)*mu/P->Pr;
   double dif = fmax(2.0*mu/q.rho, kap/(P->cv*q.rho));
   double h = G->hmin;
   return P->cfl/(2.0*dif/(h*h) + ut/h);
}

/** Pointwise residual of the constant-in-time slab:
    rv = (U(Y) - U(Yold))/dt_loc + nu z A0~V
    rg_i = -F_i + F^d_i + A~_i tau~ R + nu g^{ij} U_,j
    with R = A_i Y_,i the low-order strong residual [S](4.10)-(4.15). */
template <typename S> CEED_QFUNCTION_HELPER
int shk_residual(const ShkParams *P, const ShkGeom *G, const S Y[4],
                 const S gY[4][2], const double Yold[4],
                 S rv[4], S rg[4][2], ShkDiag *diag)
{
   ShkPoint<S> pt;
   shk_point_eval(P, G, Y, gY, pt);
   for (int c = 0; c < 4; c++)
   {
      rv[c] = Y[0]*0.0;
      for (int j = 0; j < 2; j++) { rg[c][j] = Y[0]*0.0; }
   }
   double dtl = P->dt;
   if (P->jump)
   {
      ShkPrim<double> qo; double Uo[4];
      shk_prim(P, Yold, qo);
      shk_U(P, qo, Uo);
      dtl = shk_local_dt(P, G, Yold);
      for (int c = 0; c < 4; c++) { rv[c] = (pt.U[c] - Uo[c])/dtl; }
   }
   if (diag) { diag->dtloc = dtl; diag->nu = 0.0; diag->tau00 = 0.0; }
   if (P->galerkin)
   {
      for (int c = 0; c < 4; c++)
      {
         for (int j = 0; j < 2; j++) { rg[c][j] = pt.Fd[j][c] - pt.F[j][c]; }
      }
   }
   if (P->tau == SHK_TAU_NONE || (!P->ls && P->dc == SHK_DC_NONE)) { return 1; }

   S tau[4][4];
   shk_point_matrices(P, G, pt);
   if (P->tau == SHK_TAU_HM)
   {
      if (!shk_tau_hm(P, G, pt, tau)) { return 0; }
   }
   else
   {
      return 0; // other tau types: not implemented in this header yet
   }
   S tR[4];
   for (int a = 0; a < 4; a++)
   {
      tR[a] = Y[0]*0.0;
      for (int b = 0; b < 4; b++) { tR[a] += tau[a][b]*pt.R[b]; }
   }
   if (diag) { diag->tau00 = shk_val(tau[0][0]); }
   if (P->ls)
   {
      for (int c = 0; c < 4; c++)
      {
         for (int j = 0; j < 2; j++)
         {
            S s = Y[0]*0.0;
            for (int b = 0; b < 4; b++) { s += pt.At[j][c][b]*tR[b]; }
            rg[c][j] += s;
         }
      }
   }
   if (P->dc == SHK_DC_NONE) { return 1; }

   // Discontinuity capturing, [S](3.70), (3.73), (4.24); [H](9)-(11)
   S RtR = Y[0]*0.0;
   for (int a = 0; a < 4; a++) { RtR += pt.R[a]*tR[a]; }
   S gVU = Y[0]*0.0;  // g^{jl} V_,j . U_,l  (= g^{jl} V_,j.A0~ V_,l)
   for (int j = 0; j < 2; j++)
   {
      for (int l = 0; l < 2; l++)
      {
         S s = Y[0]*0.0;
         for (int c = 0; c < 4; c++) { s += pt.Vx[j][c]*pt.Ux[l][c]; }
         gVU += G->gup[j][l]*s;
      }
   }
   S A0V[4], VA0V = Y[0]*0.0;
   for (int a = 0; a < 4; a++)
   {
      A0V[a] = Y[0]*0.0;
      for (int b = 0; b < 4; b++) { A0V[a] += pt.At0[a][b]*pt.V[b]; }
      VA0V += pt.V[a]*A0V[a];
   }
   const int zo = P->dc_zeroth && (P->dc == SHK_DC_LIN || P->dc == SHK_DC_QUAD
                                   || P->dc == SHK_DC_MIN);
   S nu = Y[0]*0.0;
   const double tiny = 1e-300;
   if (P->dc == SHK_DC_QUAD || P->dc == SHK_DC_MIN)
   {
      S den = gVU + (zo ? VA0V : Y[0]*0.0);
      if (shk_val(den) > tiny) { nu = 2.0*RtR/den; }
   }
   if (P->dc == SHK_DC_LIN)
   {
      // |[A0~] grad_xi V|_tau^2 = sum_k (A0~V_,xik).tau(A0~V_,xik) (+ zeroth)
      S den = Y[0]*0.0;
      for (int k = 0; k < 2; k++)
      {
         S w[4];
         for (int c = 0; c < 4; c++)
         {
            // x_j,xi_k (paper) = J[j][k]/2; gup = J J^T/4 -> use xix^{-1}
            w[c] = Y[0]*0.0;
         }
         // x_j,xik(paper) = (xix^{-1})[j][k]
         double a = G->xix[0][0], b = G->xix[0][1], c_ = G->xix[1][0],
                d_ = G->xix[1][1];
         double det = a*d_ - b*c_;
         double xxi[2][2] = {{ d_/det, -b/det}, {-c_/det, a/det}};
         for (int c = 0; c < 4; c++)
         {
            for (int j = 0; j < 2; j++) { w[c] += xxi[j][k]*pt.Ux[j][c]; }
         }
         for (int a1 = 0; a1 < 4; a1++)
         {
            for (int b1 = 0; b1 < 4; b1++) { den += w[a1]*tau[a1][b1]*w[b1]; }
         }
      }
      if (zo)
      {
         for (int a1 = 0; a1 < 4; a1++)
         {
            for (int b1 = 0; b1 < 4; b1++) { den += A0V[a1]*tau[a1][b1]*A0V[b1]; }
         }
      }
      if (shk_val(den) > tiny && shk_val(RtR) > tiny)
      {
         nu = shk_safe_sqrt(RtR)/shk_safe_sqrt(den);
      }
   }
   if (P->dc == SHK_DC_HM || P->dc == SHK_DC_MIN)
   {
      // [H](9): max(0, [R.A0~^{-1}R/gVU]^{1/2} - R.tau R/gVU)
      S nuhm = Y[0]*0.0;
      if (shk_val(gVU) > tiny)
      {
         S x[4];
         if (shk_solve(4, pt.At0, pt.R, x))
         {
            S RAR = Y[0]*0.0;
            for (int a = 0; a < 4; a++) { RAR += pt.R[a]*x[a]; }
            S v = shk_safe_sqrt(RAR/gVU) - RtR/gVU;
            if (shk_val(v) > 0.0) { nuhm = v; }
         }
      }
      if (P->dc == SHK_DC_HM) { nu = nuhm; }
      else if (shk_val(nuhm) < shk_val(nu)) { nu = nuhm; }
   }
   nu = P->dc_scale*nu;
   if (diag) { diag->nu = shk_val(nu); }
   for (int c = 0; c < 4; c++)
   {
      for (int j = 0; j < 2; j++)
      {
         S s = Y[0]*0.0;
         for (int l = 0; l < 2; l++) { s += G->gup[j][l]*pt.Ux[l][c]; }
         rg[c][j] += nu*s;
      }
      if (zo) { rv[c] += nu*A0V[c]; }
   }
   return 1;
}

/** Residual and tangent d(rv, rg)/d(Y, gY) at a point (12 x 12), by
    forward-mode differentiation of shk_residual(). Returns 0 on failure. */
CEED_QFUNCTION_HELPER
int shk_tangent(const ShkParams *P, const ShkGeom *G, const double Y[4],
                const double gY[4][2], const double Yold[4],
                double rv[4], double rg[4][2], double D[SHK_NIN][SHK_NIN],
                ShkDiag *diag)
{
   typedef shk_dual<double> D1;
   for (int k = 0; k < SHK_NIN; k++)
   {
      D1 Yd[4], gYd[4][2], rvd[4], rgd[4][2];
      for (int c = 0; c < 4; c++)
      {
         Yd[c] = shk_mk<double>(Y[c], k == c ? 1.0 : 0.0);
         for (int j = 0; j < 2; j++)
         {
            gYd[c][j] = shk_mk<double>(gY[c][j], k == 4 + 2*c + j ? 1.0 : 0.0);
         }
      }
      if (!shk_residual(P, G, Yd, gYd, Yold, rvd, rgd, k == 0 ? diag : 0))
      { return 0; }
      for (int c = 0; c < 4; c++)
      {
         D[c][k] = rvd[c].d;
         if (k == 0) { rv[c] = rvd[c].v; }
         for (int j = 0; j < 2; j++)
         {
            D[4 + 2*c + j][k] = rgd[c][j].d;
            if (k == 0) { rg[c][j] = rgd[c][j].v; }
         }
      }
   }
   return 1;
}

// ---------------------------------------------------------------------------
// Boundary integral, [S](4.23) last term and (5.32)-(5.39)
// ---------------------------------------------------------------------------

/** Boundary flux f = (F_i - F^d_i) n_i at a point of the boundary, with the
    natural data of @a B. The residual contribution is w |J_f| N_a f. */
template <typename S> CEED_QFUNCTION_HELPER
void shk_bdr_flux(const ShkParams *P, const ShkBdrData *B, const S Y[4],
                  const S gY[4][2], const double n[2], S f[4])
{
   typedef shk_dual<S> D;
   ShkPrim<S> q;
   shk_prim(P, Y, q);
   S gu[2][2], gT[2];
   for (int j = 0; j < 2; j++)
   {
      D Yd[4];
      for (int c = 0; c < 4; c++) { Yd[c] = shk_mk<S>(Y[c], gY[c][j]); }
      ShkPrim<D> qd;
      shk_prim(P, Yd, qd);
      gu[0][j] = qd.u[0].d; gu[1][j] = qd.u[1].d; gT[j] = qd.T.d;
   }
   S F0[4], F1[4];
   shk_F(P, q, 0, F0);
   shk_F(P, q, 1, F1);
   for (int c = 0; c < 4; c++) { f[c] = F0[c]*n[0] + F1[c]*n[1]; }
   if (B && B->sigma_n)
   {
      // replace the pressure part of the normal momentum flux by the
      // prescribed total normal stress (p - tau_nn); tau_tn = q_n = 0
      S un = q.u[0]*n[0] + q.u[1]*n[1];
      for (int i = 0; i < 2; i++) { f[1 + i] = f[1 + i] - q.p*n[i] + B->sigma_val*n[i]; }
      f[3] = f[3] - q.p*un + B->sigma_val*un;
      return;
   }
   if (B && B->no_visc) { return; }
   S tau[2][2], hq[2];
   shk_stress(P, q, gu, gT, tau, hq);
   S tn[2], qn = hq[0]*n[0] + hq[1]*n[1];
   for (int i = 0; i < 2; i++) { tn[i] = tau[i][0]*n[0] + tau[i][1]*n[1]; }
   if (B && B->no_shear)
   {
      S tnn = tn[0]*n[0] + tn[1]*n[1];
      tn[0] = tnn*n[0]; tn[1] = tnn*n[1];
   }
   if (B && B->no_heat) { qn = qn*0.0; }
   f[1] -= tn[0];
   f[2] -= tn[1];
   f[3] -= tn[0]*q.u[0] + tn[1]*q.u[1] - qn;
}

/// Boundary flux and its tangent df/d(Y, gY) (4 x 12).
CEED_QFUNCTION_HELPER
void shk_bdr_tangent(const ShkParams *P, const ShkBdrData *B,
                     const double Y[4], const double gY[4][2],
                     const double n[2], double f[4], double D[4][SHK_NIN])
{
   typedef shk_dual<double> D1;
   for (int k = 0; k < SHK_NIN; k++)
   {
      D1 Yd[4], gYd[4][2], fd[4];
      for (int c = 0; c < 4; c++)
      {
         Yd[c] = shk_mk<double>(Y[c], k == c ? 1.0 : 0.0);
         for (int j = 0; j < 2; j++)
         {
            gYd[c][j] = shk_mk<double>(gY[c][j], k == 4 + 2*c + j ? 1.0 : 0.0);
         }
      }
      shk_bdr_flux(P, B, Yd, gYd, n, fd);
      for (int c = 0; c < 4; c++)
      {
         D[c][k] = fd[c].d;
         if (k == 0) { f[c] = fd[c].v; }
      }
   }
}

#endif // MFEM_QF_SHAKIB_H
