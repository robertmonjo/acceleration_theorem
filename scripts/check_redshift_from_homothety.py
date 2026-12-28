# -*- coding: utf-8 -*-
"""The redshift law of the reconstruction, derived from its homothety.

The redshift law 1 + z = t_0 / (t_e sqrt(g_00(r'_e))) of the paper is derived here.

Part A. xi = t d_t is a homothetic vector of the observer metric: L_xi g = 2 g. Every component
of Eq. eq:metric is t^2, t dt or dt^2 times a function of r' alone, and t d_t rescales all three alike.

Part B. Along an affinely parametrised null geodesic with tangent p, the quantity g(xi, p) is
conserved: its derivative is (1/2)(L_xi g)(p, p) = g(p, p) = 0.

Part C. A comoving observer at r' has four-velocity u = d_t / sqrt(g_00(r')), so the frequency it
measures is omega = g(u, p) = g(xi, p) / (t sqrt(g_00)). With g(xi, p) conserved and g_00(0) = 1
at the observer, the ratio of emitted to received frequency is the stated law.
"""
import sympy as sp

t, r, t0, k = sp.symbols("t r t_0 k", positive=True)
th, ph = sp.symbols("theta phi")
b = sp.sqrt(1 - k * r**2)
g00 = 1 + 2 * (b - 1) / k
X = [t, r, th, ph]
g = sp.Matrix([[g00, -(t / t0) * r / b, 0, 0],
               [-(t / t0) * r / b, -(t / t0)**2 / b**2, 0, 0],
               [0, 0, -(t / t0)**2 * r**2, 0],
               [0, 0, 0, -(t / t0)**2 * r**2 * sp.sin(th)**2]])

print("=" * 78)
print("A. xi = t d_t is homothetic: L_xi g = 2 g")
print("=" * 78)
xi = [t, 0, 0, 0]
Lg = sp.zeros(4, 4)
for m in range(4):
    for n in range(4):
        Lg[m, n] = (sum(xi[l] * sp.diff(g[m, n], X[l]) for l in range(4))
                    + sum(g[l, n] * sp.diff(xi[l], X[m]) for l in range(4))
                    + sum(g[m, l] * sp.diff(xi[l], X[n]) for l in range(4)))
diff = (Lg - 2 * g).applyfunc(sp.simplify)
print("   L_xi g - 2 g =", "0" if diff == sp.zeros(4, 4) else diff)
assert diff == sp.zeros(4, 4)

print()
print("=" * 78)
print("B. g(xi, p) is conserved along null geodesics")
print("=" * 78)
print("   d/dlambda g(xi,p) = p^m p^n nabla_m xi_n = (1/2)(L_xi g)(p,p) = g(p,p) = 0 .")

print()
print("=" * 78)
print("C. the redshift law")
print("=" * 78)
re_ = sp.Symbol("r_e", positive=True)
te = sp.Symbol("t_e", positive=True)
Q = sp.Symbol("Q", positive=True)                   # the conserved g(xi, p)
omega = lambda tt, rr: Q / (tt * sp.sqrt(g00.subs(r, rr)))
ratio = sp.simplify(omega(te, re_) / omega(t0, 0))
print("   omega_e / omega_o =", ratio)
target = t0 / (te * sp.sqrt(g00.subs(r, re_)))
assert sp.simplify(ratio - target) == 0
assert sp.simplify(g00.subs(r, 0) - 1) == 0
print("   = t_0 / (t_e sqrt(g_00(r'_e))), using g_00(0) = 1 at the observer.")
print()
print("ALL CHECKS PASSED.")
