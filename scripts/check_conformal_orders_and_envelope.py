# -*- coding: utf-8 -*-
'''Orders of conformality, growth, and the envelope as the inverse of the chart.

Three questions are settled here, because they are easy to conflate.

Part A grades conformality by order. The defect `D = rho' - rho/S_K` of a normalised radial
chart `rho = r + a_2 r^2 + a_3 r^3 + ...` has no constant term for any such chart, so asking
for conformality at the observer, or on an open set, is either vacuous or the full condition:
the equation is pointwise, and on an open set it integrates to the one chart. The informative
coefficients are the next two: the defect is `O(r^2)` exactly when `a_2 = 0`, and `O(r^3)` when
in addition `a_3 = K/12`.

Part B shows that first-order conformality and strict growth are independent. Equidistant and
orthographic charts are first-order conformal and do not grow; a chart with a positive quadratic
term grows and is not first-order conformal. What does give the growth is second-order
conformality, whose cubic coefficient `K/12` is positive exactly when the curvature is.

Part C identifies the envelopes. Inverting the conformal chart gives `u_0 arctan(u/u_0)` for
positive curvature and `u_star artanh(u/u_star)` for negative, with `u_0 = u_star = 2/sqrt|K|`,
which are the two envelopes used in this programme. The envelope undoes the chart, the sign of
its cubic coefficient follows the sign of the curvature, and the domain of the second is the
reach of the chart it inverts.
'''
import sympy as sp

g = sp.Symbol("gamma", positive=True)
r, rho = sp.symbols("r rho", positive=True)

print("=" * 78)
print("A. Conformality graded by order")
print("=" * 78)
a2, a3, a4 = sp.symbols("a_2 a_3 a_4")
gen = g + a2 * g**2 + a3 * g**3 + a4 * g**4
P = sp.Poly(sp.expand(sp.series(sp.diff(gen, g) - gen / sp.sin(g), g, 0, 4).removeO()), g)
d0, d1, d2 = (P.coeff_monomial(1), P.coeff_monomial(g),
              sp.simplify(P.coeff_monomial(g**2)))
print("   defect coefficients:  r^0 = %s,  r^1 = %s,  r^2 = %s" % (d0, d1, d2))
assert d0 == 0
assert sp.simplify(d1 - a2) == 0
assert sp.simplify(sp.solve(sp.Eq(d2, 0), a3)[0] - sp.Rational(1, 12)) == 0
print("   order 0: automatic.  order 1: a_2 = 0.  order 2: also a_3 = K/12.")
print("   a chart conformal on an open set solves the same equation there, so it is the")
print("   conformal chart; locality is not a weakening.")

print()
print("=" * 78)
print("B. First-order conformality and growth are independent")
print("=" * 78)
CASES = [
    ("conformal, 2 tan(g/2)", 2 * sp.tan(g / 2)),
    ("perspective, g sec(g/2)", g / sp.cos(g / 2)),
    ("equidistant, g", g),
    ("orthographic, sin g", sp.sin(g)),
    ("g + g^2", g + g**2),
    ("g - g^2/4", g - g**2 / 4),
]
print("   %-26s %-8s %-10s %s" % ("chart", "a_2", "1st-order", "factor rho/g"))
print("   " + "-" * 66)
seen = {}
for name, rh in CASES:
    s_ = sp.expand(sp.series(rh, g, 0, 4).removeO())
    A2 = sp.simplify(s_.coeff(g, 2))
    dD = sp.simplify(sp.diff(sp.simplify(rh / g), g))
    v = [float(dD.subs(g, x)) for x in (0.2, 0.6, 1.0)]
    grows = all(x > 1e-12 for x in v)
    flat = all(abs(x) < 1e-12 for x in v)
    word = "grows" if grows else ("constant" if flat else "CONTRACTS")
    seen[name] = (A2 == 0, grows)
    print("   %-26s %-8s %-10s %s" % (name, A2, "yes" if A2 == 0 else "no", word))

assert seen["equidistant, g"] == (True, False)
assert seen["orthographic, sin g"] == (True, False)
assert seen["g + g^2"] == (False, True)
print()
print("   not sufficient: equidistant and orthographic are first-order conformal and do")
print("   not grow.  not necessary: g + g^2 grows and is not first-order conformal.")

print()
print("   what does hold: with a_2 = 0 the factor is 1 + a_3 g^2 + ..., which grows")
print("   exactly when a_3 > 0, and second-order conformality fixes a_3 = K/12.")
A3 = sp.Symbol("a_3")
fac = sp.simplify((g + A3 * g**3) / g)
assert sp.simplify(sp.diff(fac, g) - 2 * A3 * g) == 0

print()
print("=" * 78)
print("C. The envelopes are the inverse of the conformal chart")
print("=" * 78)
K = sp.Symbol("K", positive=True)
chart_p = 2 / sp.sqrt(K) * sp.tan(sp.sqrt(K) * r / 2)
inv_p = sp.solve(sp.Eq(chart_p, rho), r)[0]
u0 = 2 / sp.sqrt(K)
assert sp.simplify(inv_p - u0 * sp.atan(rho / u0)) == 0
print("   K > 0:  inverse of the chart is u_0 arctan(rho/u_0), u_0 = 2/sqrt K   [exact]")

for Kv in (sp.Rational(1, 4), 1, 4):
    us = 2 / sp.sqrt(Kv)
    for rv in (0.3, 1.0, 2.5):
        back = float(us * sp.atanh(float(us * sp.tanh(sp.sqrt(Kv) * rv / 2)) / us))
        assert abs(back - rv) < 1e-12, (Kv, rv, back)
print("   K < 0:  u_star artanh(rho/u_star) inverts the tanh chart, u_star = 2/sqrt|K|")
print("           checked at |K| = 1/4, 1, 4 and r = 0.3, 1.0, 2.5 to 1e-12")

u = sp.Symbol("u")
w_at = sp.series(sp.atan(u), u, 0, 4).removeO().coeff(u, 3)
w_ah = sp.series(sp.atanh(u), u, 0, 4).removeO().coeff(u, 3)
assert w_at == -sp.Rational(1, 3) and w_ah == sp.Rational(1, 3)
print("   cubic coefficients: arctan %s, artanh %s: the sign follows the curvature."
      % (w_at, w_ah))

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   Conformality on an open set is the full condition, not a weakening. Graded by")
print("   order it is vacuous at order zero, equals the vanishing of the quadratic term")
print("   at order one, and fixes the cubic coefficient at K/12 at order two. Growth is")
print("   independent of the first and implied by the second together with K > 0. The")
print("   two published envelopes are the inverse of the conformal chart, one per sign")
print("   of the curvature, with u_0 = u_star = 2/sqrt|K|.")
print()
print("ALL CHECKS PASSED.")
