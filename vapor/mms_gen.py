#!/usr/bin/env python3
# Manufactured forcing of Section 4.1 (1D): strong form (88)-(90).
import sympy as sp
x, t = sp.symbols('x t', real=True)
mu, We, kap, g = sp.symbols('mu0 We kappa gamma', positive=True)
pi = sp.pi
rho = sp.Rational(1,2) + sp.Rational(1,10)*sp.sin(pi*t)*sp.cos(2*pi*x)
u = sp.sin(pi*t)*sp.cos(2*pi*x)
th = sp.Rational(85,100) + sp.Rational(1,10)*sp.sin(pi*t)*sp.sin(4*pi*x)
c = sp.Rational(8,27)/(g-1)
p = 8*th*rho/(27*(1-rho)) - rho**2
psi = -rho + sp.Rational(8,27)*th*sp.log(rho/(1-rho)) - c*th*sp.log(th) + c*th
H = sp.Rational(8,27)*rho*(sp.log(rho/(1-rho)) - sp.log(th)/(g-1))
rx = sp.diff(rho, x)
rhoE = rho*psi - th*H + rho*u**2/2 + rx**2/(2*We)
ux = sp.diff(u, x)
tau = mu*(2*ux - sp.Rational(2,3)*ux)
sig = (rho*sp.diff(rho, x, 2) + rx**2/2 - rx**2)/We
q = -kap*sp.diff(th, x)
Pi = rho*ux*rx/We
fm = sp.diff(rho, t) + sp.diff(rho*u, x)
fu = sp.diff(rho*u, t) + sp.diff(rho*u*u + p - tau - sig, x)
fE = sp.diff(rhoE, t) + sp.diff((rhoE + p)*u - (tau + sig)*u + q + Pi, x)
rep, (e1, e2, e3) = sp.cse([fm, fu, fE], optimizations='basic')
lines = []
for s, e in rep:
    lines.append('   const double %s = %s;' % (s, sp.ccode(e)))
lines.append('   f[0] = %s;' % sp.ccode(e1))
lines.append('   f[1] = %s;' % sp.ccode(e2))
lines.append('   f[2] = %s;' % sp.ccode(e3))
print('\n'.join(lines))
