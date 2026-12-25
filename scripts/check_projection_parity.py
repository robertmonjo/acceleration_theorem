# -*- coding: utf-8 -*-
"""Why the curvature of the slice cannot produce the quadratic coefficient.

The cartographic picture is right and it is not enough. Laying a positively curved sphere flat
does force distortion, and the manuscript uses that picture to motivate an expanding
identification. What the picture cannot do is produce `c_1`, and the reason is an order count.

Part A takes the five classical rotationally symmetric projections of a sphere of fixed radius,
each normalised at the observer, and reads the jet of

    F(d) = d + c_1 d^2 + c_2 d^3 + O(d^4) .

Every one of them has `c_1 = 0`. That is not a coincidence about these five maps: a projection
of a fixed sphere commutes with the reflection `d -> -d` through the observer, so `F` is odd and
no quadratic term can survive. Curvature enters at `c_2`, which is cubic in `F`. Since the
inferred deceleration is `q_app = -2c_1`, the intrinsic curvature of the slice does not reach it.

Part B then shows where `c_1` does come from. The projection factor of the manuscript is
evaluated along the observer's past light cone, so the sphere sampled at angle `gamma` has a
smaller radius than the one at the observer. That breaks the reflection, and the quadratic term
appears, with the value the manuscript derives by another route.

This is the computational content of the sentence that the coefficient vanishes on a slice of
constant time and is non-zero only because the identification is sampled along the cone.
"""
import sympy as sp

d, R = sp.symbols("d R", positive=True)

print("=" * 78)
print("A. Projections of a sphere of FIXED radius R, normalised at the observer")
print("=" * 78)
print("   F(d) = d + c_1 d^2 + c_2 d^3 + O(d^4),  d the geodesic distance from the observer")
print()

gam = d / R                                    # polar angle = geodesic distance / R
PROJECTIONS = [
    ("equidistant (arc length)", d),
    ("stereographic", 2 * R * sp.tan(gam / 2)),
    ("gnomonic", R * sp.tan(gam)),
    ("orthographic", R * sp.sin(gam)),
    ("Lambert, equal area", 2 * R * sp.sin(gam / 2)),
]

print("   %-28s %-10s %s" % ("projection", "c_1", "c_2"))
print("   " + "-" * 62)
for name, F in PROJECTIONS:
    ser = sp.series(F, d, 0, 4).removeO().expand()
    assert sp.simplify(ser.coeff(d, 1) - 1) == 0, ("normalisation", name)
    c1 = sp.simplify(ser.coeff(d, 2))
    c2 = sp.simplify(ser.coeff(d, 3))
    print("   %-28s %-10s %s" % (name, c1, c2))
    assert c1 == 0, (name, c1)

print()
print("   every c_1 vanishes, and the reason is parity: a projection of a fixed sphere")
print("   commutes with d -> -d through the observer, so F is odd")

# the parity statement itself, for a general smooth odd profile
f = sp.Function("f")
odd = sp.Symbol("odd")
print()
print("   check: if F is odd then its even Taylor coefficients vanish, c_1 among them")
gen = sum(sp.Symbol("a_%d" % n) * d**n for n in range(1, 5))
isodd = sp.expand(gen.subs(d, -d) + gen)
for n in (2, 4):
    assert sp.simplify(isodd.coeff(d, n) - 2 * sp.Symbol("a_%d" % n)) == 0
print("        F(-d) + F(d) = 0 forces a_2 = a_4 = ... = 0")

print()
print("=" * 78)
print("B. The same factor evaluated along the past light cone")
print("=" * 78)

g, t0, zeta, al, t = sp.symbols("gamma t_0 zeta alpha t", positive=True)
Delta = (1 + zeta) / ((t / t0) * sp.cos(g) + zeta)      # the perspective factor
print("   Delta(t,gamma) = (1+zeta)/((t/t_0) cos gamma + zeta),  zeta in (-1,1]")
print()

u_fixed = g * Delta.subs(t, t0)**al
c1_fixed = sp.simplify(sp.series(u_fixed, g, 0, 3).removeO().expand().coeff(g, 2))
print("   sampled on the slice t = t_0        c_1 = %s" % c1_fixed)
assert c1_fixed == 0

# along the cone at k = 1: dt/dgamma = -t_0, so t = t_0 (1 - gamma) to the order that matters
u_cone = g * Delta.subs(t, t0 * (1 - g))**al
c1_cone = sp.simplify(sp.series(u_cone, g, 0, 3).removeO().expand().coeff(g, 2))
print("   sampled along the cone, t = t_0(1-gamma)   c_1 = %s" % c1_cone)
assert sp.simplify(c1_cone - al / (1 + zeta)) == 0
print()
print("   which is alpha/(1+zeta), the value the manuscript obtains from the one-jet of")
print("   Delta at the observer, by a different route; here it is read off the series.")

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   The curvature of the slice sets c_2 and cannot set c_1: any projection of a fixed")
print("   sphere is odd about the observer. The quadratic coefficient, and with it")
print("   q_app = -2c_1, exists only because the sphere sampled at angle gamma is the one")
print("   at an earlier time, and is therefore smaller. The effect is of the light cone,")
print("   not of the geometry of any single slice.")
print()
print("ALL CHECKS PASSED.")
