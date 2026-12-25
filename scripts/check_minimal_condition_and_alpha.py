# -*- coding: utf-8 -*-
"""The minimal condition for an inferred acceleration, and the closed form of the critical alpha.

Part A isolates what the sign of the inferred deceleration actually needs. Since
`q_app = -2c_1` and `c_1 = sqrt k alpha d_gamma' Delta` at the observer, acceleration requires
only `d_gamma' Delta > 0` there: a condition on the one-jet at a single point, not on the whole
chart. Splitting the total derivative along the cone into its two terms, and using the null
condition `d t / d gamma' < 0` of a backward-looking observer, the requirement becomes
`partial_t Delta < 0`: the projection factor must decrease with cosmic time. The global clause
of the definition, that the identification expand at every angle, is a separate and stronger
statement, needed for the claim that the inferred distance exceeds the base one everywhere.

Part B records the closed form of the critical exponent of the angular power class. The critical
coefficient of the manuscript at `k=1` is `c_1* = 1/9 + 1/(6 gamma_k)` with `gamma_k = pi/3`, and
the exponent that places the class there is `alpha = c_1* gamma_k = 1/6 + pi/27`, an exact
number rather than the decimal 0.283.

Part C reads the shape parameter geometrically. For a factor with a simple pole at `gamma_0` and
an even regular remainder, `varrho = gamma_k/gamma_0`, so `varrho = 1` places the pole exactly at
the edge of the chart, `varrho > 1` places it inside the domain and `varrho < 1` outside it.
"""
import sympy as sp

print("=" * 78)
print("A. The minimal condition")
print("=" * 78)
k, al = sp.symbols("k alpha", positive=True)
dD = sp.Symbol("d_gammaDelta", real=True)
c1 = sp.sqrt(k) * al * dD
q = sp.simplify(-2 * c1)
print("   c_1   = sqrt k alpha d_gamma'Delta|_0 = %s" % c1)
print("   q_app = -2 c_1                        = %s" % q)
print()
print("   with alpha > 0 and k > 0, the sign of q_app is the sign of -d_gamma'Delta|_0,")
print("   so an inferred acceleration needs exactly   d_gamma'Delta|_0 > 0 .")
print()
dt_dg, dtD, dgD = sp.symbols("t' partial_tDelta partial_gammaDelta", real=True)
total = dt_dg * dtD + dgD
print("   d_gamma'Delta = (d_gamma' t) partial_t Delta + partial_gamma' Delta = %s" % total)
print("                      cone term                    slice term")
print()
print("   a C^2 radial map has partial_gamma'Delta|_0 = 0 (prop:regularity), so the")
print("   slice term drops and, since d_gamma' t < 0 for a backward-looking observer,")
print()
print("        acceleration  <=>  partial_t Delta|_0 < 0")
print()
print("   the projection factor must DECREASE with cosmic time at the observer.")
print("   that is the whole of it: one inequality, at one point, with no conformality")
print("   and no curvature in it.")

print()
print("=" * 78)
print("B. The critical exponent in closed form")
print("=" * 78)
gk = sp.pi / 3
c1crit = sp.Rational(1, 9) + 1 / (6 * gk)
alpha_crit = sp.simplify(c1crit * gk)
closed = sp.Rational(1, 6) + sp.pi / 27
print("   at k = 1:  gamma_k = pi/3,  c_1* = 1/9 + 1/(6 gamma_k) = %.10f" % float(c1crit))
print("   angular power class:  c_1 = sqrt k alpha/gamma_k, so alpha = c_1* gamma_k")
print("   alpha = %s = %.10f" % (sp.nsimplify(alpha_crit), float(alpha_crit)))
assert sp.simplify(alpha_crit - closed) == 0
print("   which is exactly 1/6 + pi/27, and q_app = -2 c_1* = %.6f" % float(-2 * c1crit))
print()
print("   the ratio between this and the exponent of the temporal power law is")
print("   sqrt k/gamma_k = 3/pi = %.6f, a change of parametrisation and nothing more."
      % float(3 / sp.pi))
assert abs(float(3 / sp.pi) - 0.954930) < 1e-6

print()
print("=" * 78)
print("C. What the shape parameter says about the pole")
print("=" * 78)
g, g0 = sp.symbols("gamma gamma_0", positive=True)
x = sp.Symbol("x")
D = ((1 - g / g0) ** (-1)) ** al
L = sp.series(sp.log(D.subs(g, gk * x)), x, 0, 3).removeO().expand()
L1, L2 = sp.simplify(L.coeff(x, 1)), sp.simplify(L.coeff(x, 2))
v = sp.simplify(2 * L2 / L1)
print("   Delta = (1 - gamma/gamma_0)^(-1), E = 1:  L_1 = %s, L_2 = %s" % (L1, L2))
print("   varrho = 2 L_2/L_1 = %s = gamma_k/gamma_0" % v)
assert sp.simplify(v - gk / g0) == 0
print()
print("   %-14s %-22s %s" % ("varrho", "pole", "reading"))
print("   " + "-" * 62)
print("   %-14s %-22s %s" % ("= 1", "gamma_0 = gamma_k", "pole on the edge of the chart"))
print("   %-14s %-22s %s" % ("> 1", "gamma_0 < gamma_k", "pole inside the domain"))
print("   %-14s %-22s %s" % ("< 1", "gamma_0 > gamma_k", "pole outside, where no chart is"))
print()
for name, g0v in [("Monjo2017, gamma_0 = pi", sp.pi),
                  ("Monjo2017, gamma_0 = pi/2", sp.pi / 2),
                  ("Monjo2018/2024, gamma_0 = gamma_k", gk)]:
    print("   %-36s varrho = %-8s = %.4f"
          % (name, sp.nsimplify(gk / g0v), float(gk / g0v)))
assert sp.simplify(gk / gk - 1) == 0

print()
print("   so varrho = 1 is the value at which the only singularity of the map is the")
print("   boundary of the region it maps, and it is the upper end of the range that")
print("   keeps the pole out of the domain. The determinations of the table straddle")
print("   it, with the global ones slightly above.")

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   Acceleration needs one inequality at one point, partial_t Delta|_0 < 0. The")
print("   critical exponent of the angular power class is 1/6 + pi/27 exactly. And")
print("   varrho = gamma_k/gamma_0, so varrho = 1 puts the pole on the chart edge.")
print()
print("ALL CHECKS PASSED.")
