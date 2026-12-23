// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#ifndef RBVMS_HDIV_PROBLEMS_HPP
#define RBVMS_HDIV_PROBLEMS_HPP

#include "mfem.hpp"
#include <cmath>

namespace rbvms_hdiv
{

using namespace mfem;

/** Case definition: initial condition (time < 0), boundary velocity
    (time >= 0), body force per unit volume and, if known, the exact
    solution. */
class Problem
{
public:
   real_t rho = 1.0, mu = 0.01;
   virtual ~Problem() = default;
   /// Velocity: initial condition for t < 0, boundary data for t >= 0
   virtual void Velocity(const Vector &x, real_t t, Vector &u) const = 0;
   /// Initial pressure
   virtual real_t Pressure(const Vector &x) const { return 0.0; }
   /// Velocity gradient of the exact solution (if HasExact())
   virtual void VelocityGradient(const Vector &x, DenseMatrix &g) const
   { g = 0.0; }
   /// Body force
   virtual void Force(const Vector &x, real_t t, Vector &f) const { f = 0.0; }
   /// True if Velocity() for t >= 0 and Pressure() are an exact solution
   virtual bool HasExact() const { return false; }
};

/** Lid-driven cavity on the unit square: fluid at rest at t < 0; for t >= 0
    the lid y = 1 moves with velocity (1, 0), the other walls are at rest. */
class LidDrivenCavity : public Problem
{
public:
   void Velocity(const Vector &x, real_t t, Vector &u) const override
   {
      u = 0.0;
      if (t >= 0.0 && x(1) > 1.0 - 1e-8) { u(0) = 1.0; }
   }
};

/** Lid-driven cavity with a regularized lid velocity
    u = (16 x^2 (1 - x)^2, 0), which vanishes at the corners (no velocity
    discontinuity there). */
class RegularizedCavity : public Problem
{
public:
   void Velocity(const Vector &x, real_t t, Vector &u) const override
   {
      u = 0.0;
      if (t >= 0.0 && x(1) > 1.0 - 1e-8)
      {
         const real_t s = x(0)*(1.0 - x(0));
         u(0) = 16.0*s*s;
      }
   }
};

/** Manufactured steady solution (2D):
      u = (sin(pi x) cos(pi y), -cos(pi x) sin(pi y)),  div u = 0,
      p = sin(pi x) sin(pi y),
      f = rho (u.grad) u + grad p - mu lap u.
    The velocity is also the initial condition and the boundary data, so the
    strong normal velocity is its H(div) interpolant and the tangential
    velocity is imposed weakly. */
class Manufactured : public Problem
{
public:
   void Velocity(const Vector &x, real_t t, Vector &u) const override
   {
      const real_t X = M_PI*x(0), Y = M_PI*x(1);
      u(0) = sin(X)*cos(Y);
      u(1) = -cos(X)*sin(Y);
   }
   real_t Pressure(const Vector &x) const override
   {
      return sin(M_PI*x(0))*sin(M_PI*x(1));
   }
   void VelocityGradient(const Vector &x, DenseMatrix &g) const override
   {
      const real_t X = M_PI*x(0), Y = M_PI*x(1);
      g(0,0) = M_PI*cos(X)*cos(Y);
      g(0,1) = -M_PI*sin(X)*sin(Y);
      g(1,0) = M_PI*sin(X)*sin(Y);
      g(1,1) = -M_PI*cos(X)*cos(Y);
   }
   void Force(const Vector &x, real_t t, Vector &f) const override
   {
      const real_t X = M_PI*x(0), Y = M_PI*x(1);
      Vector u(2);
      Velocity(x, 0.0, u);
      // (u.grad) u = (pi/2) (sin 2X, sin 2Y); lap u = -2 pi^2 u
      f(0) = rho*0.5*M_PI*sin(2*X) + M_PI*cos(X)*sin(Y)
             + 2*M_PI*M_PI*mu*u(0);
      f(1) = rho*0.5*M_PI*sin(2*Y) + M_PI*sin(X)*cos(Y)
             + 2*M_PI*M_PI*mu*u(1);
   }
   bool HasExact() const override { return true; }
};

} // namespace rbvms_hdiv

#endif
