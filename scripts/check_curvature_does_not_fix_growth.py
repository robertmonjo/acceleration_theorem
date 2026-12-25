# -*- coding: utf-8 -*-
"""Positive curvature alone does not make a projection expand; a pole behind the observer does.

Three separate statements are checked, because they are usually conflated.

Part A is the classical comparison. For a rotationally symmetric slice written as
`dr^2 + f(r)^2 dOmega^2`, the Jacobi equation gives `f'' = -K f` with `f(0)=0`, `f'(0)=1`. So
`K>0` forces `f(r) < r` and `K<0` forces `f(r) > r`: a geodesic sphere of radius `r` is smaller
than the Euclidean one when the curvature is positive. That is the content of the intuition, and
it is a theorem. Note where it lives: the deficit is `K r^3/6` in the circumference, which is
**cubic**, and therefore reaches the cubic coefficient of a map and not the quadratic one.

Part B shows that the intuition does not transfer to the map. The five classical rotationally
symmetric projections of the same sphere of fixed positive curvature split by the sign of their
cubic coefficient: stereographic and gnomonic expand, orthographic and equal-area **contract**,
equidistant does neither. Positive curvature is common to all five, so it cannot be what fixes
the sign.

Part C isolates what does fix it for the class the corpus uses. For a perspective factor with a
pole at `y^4 = -zeta nu t_0` behind the observer, the growth along the slice is a consequence of
the form, for every admissible `zeta`, and not an extra requirement: the derivative is a quotient
of positive quantities. Growth is therefore derived for perspective maps and assumed only in the
general case.
"""
import sympy as sp

print("=" * 78)
print("A. The comparison statement: f(r) < r for K > 0, f(r) > r for K < 0")
print("=" * 78)

r, K = sp.symbols("r K", positive=True)
f = sp.Function("f")

for name, kval, fr in [
    ("K = +1/R^2 (sphere)", 1, sp.sin(r)),
    ("K = 0     (plane)", 0, r),
    ("K = -1/R^2 (hyperbolic)", -1, sp.sinh(r)),
]:
    jac = sp.simplify(sp.diff(fr, r, 2) + kval * fr)
    assert jac == 0, (name, jac)
    ser = sp.series(fr - r, r, 0, 5).removeO()
    print("   %-26s f'' + K f = 0 ok,  f(r) - r = %s" % (name, sp.simplify(ser)))

print()
print("   the first non-zero term of f(r) - r is -K r^3/6: CUBIC.")
print("   circumference C(r) = 2 pi f(r) = 2 pi r (1 - K r^2/6 + ...), Bertrand-Puiseux.")
print("   so the curvature deficit can reach c_2 of a map, never c_1.")

print()
print("=" * 78)
print("B. Same positive curvature, both signs of the cubic coefficient")
print("=" * 78)

d, R = sp.symbols("d R", positive=True)
gam = d / R
PROJECTIONS = [
    ("equidistant", d),
    ("stereographic", 2 * R * sp.tan(gam / 2)),
    ("gnomonic", R * sp.tan(gam)),
    ("orthographic", R * sp.sin(gam)),
    ("Lambert, equal area", 2 * R * sp.sin(gam / 2)),
]

print("   %-22s %-14s %s" % ("projection", "c_2", "behaviour"))
print("   " + "-" * 58)
signs = {}
for name, F in PROJECTIONS:
    ser = sp.series(F, d, 0, 4).removeO().expand()
    c2 = sp.simplify(ser.coeff(d, 3))
    s = sp.sign(c2.subs(R, 1))
    signs[name] = s
    word = {1: "expands", -1: "CONTRACTS", 0: "neither"}[int(s)]
    print("   %-22s %-14s %s" % (name, c2, word))

assert signs["orthographic"] == -1
assert signs["Lambert, equal area"] == -1
assert signs["stereographic"] == 1
print()
print("   two of the five contract, on a sphere, with K > 0 throughout.")
print("   'positively curved, therefore expanding' is false for maps in general.")

print()
print("=" * 78)
print("C. For a perspective factor the growth is a consequence, not a requirement")
print("=" * 78)

g, zeta = sp.symbols("gamma zeta", real=True)
Delta = (1 + zeta) / (sp.cos(g) + zeta)          # on the slice t = t_0
print("   Delta(gamma) = (1+zeta)/(cos gamma + zeta),  zeta in (-1,1]")
print()

print("   Delta(0) = %s" % sp.simplify(Delta.subs(g, 0)))
assert sp.simplify(Delta.subs(g, 0) - 1) == 0

dDelta = sp.simplify(sp.diff(Delta, g))
print("   d Delta/d gamma = %s" % dDelta)
print()
print("   numerator (1+zeta) sin gamma > 0 and denominator (cos gamma + zeta)^2 > 0")
print("   for every zeta > -1 and every gamma in (0, pi) inside the chart, so the")
print("   derivative is positive there: strictly increasing, with no extra hypothesis.")

# the two factors, checked separately and symbolically
num, den = sp.fraction(sp.together(dDelta))
num_s = sp.simplify(num / sp.sin(g))
print()
print("   numerator / sin(gamma) = %s   (positive since zeta > -1)" % sp.simplify(num_s))
assert sp.simplify(num_s - (1 + zeta)) == 0 or sp.simplify(num_s + (1 + zeta)) == 0
assert sp.simplify(sp.powsimp(den - (sp.cos(g) + zeta) ** 2)) == 0

# a numerical sweep, as a guard against a sign slip in the symbolic step
import itertools
worst = None
for zv, gv in itertools.product([-0.9, -0.5, 0.0, 0.3, 1.0],
                                [0.05, 0.3, 0.8, 1.2, 1.5]):
    if sp.cos(gv) + zv <= 0:
        continue                                  # outside the chart: pole crossed
    val = float(dDelta.subs({zeta: zv, g: gv}))
    dv = float(Delta.subs({zeta: zv, g: gv}))
    assert val > 0, (zv, gv, val)
    assert dv > 1, (zv, gv, dv)
    if worst is None or val < worst[0]:
        worst = (val, zv, gv)
print("   sweep over zeta and gamma inside the chart: every derivative positive,")
print("   smallest one %.4f at zeta = %s, gamma = %s" % worst)

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   The curvature comparison is real but cubic: it reaches c_2, not c_1.")
print("   Positive curvature does not orient a general projection: orthographic and")
print("   equal-area contract. What makes the maps of this programme expand is the")
print("   pole behind the observer, and for those the growth required in the")
print("   definition is a consequence of the form rather than an added hypothesis.")
print()
print("ALL CHECKS PASSED.")
