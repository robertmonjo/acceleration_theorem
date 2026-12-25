# -*- coding: utf-8 -*-
"""Which part of the theorem survives without the cone, that is without homogeneity?

Three links are separated:
  1. closedness          : finite-time Big Bang + regularity + inf_x vol(B(x,r)) > 0
  2. radial machinery    : needs ISOTROPY AT THE OBSERVER, not homogeneity of the leaf
  3. the sign            : the shift q_app - q_base = -2c_1 <= 0 holds for ANY base

What does NOT survive are the NUMBERS (q_base=0, j_base=k-1, k=1), which come from the cone.
"""
import sympy as sp

z, d, c1, c2, qb, jb, al = sp.symbols("z d c_1 c_2 q_base j_base alpha", real=True)

print("=" * 78)
print("A) The jet lemma is already general: no property of the base is used")
print("=" * 78)
B2 = -(1 + qb) / 2
B3 = (2 + 4 * qb + 3 * qb**2 - jb) / 6
d_base = z + B2 * z**2 + B3 * z**3
F = lambda x: x + c1 * x**2 + c2 * x**3
d_app = sp.expand(sp.series(F(d_base), z, 0, 4).removeO())
A2 = sp.simplify(d_app.coeff(z, 2))
A3 = sp.simplify(d_app.coeff(z, 3))
q_app = sp.simplify(-2 * A2 - 1)
j_app = sp.simplify(12 * A2**2 + 4 * A2 - 6 * A3 + 1)
print("   q_app =", q_app)
print("   q_app - q_base =", sp.simplify(q_app - qb), "   <-- shift, for EVERY base")
assert sp.simplify(q_app - qb + 2 * c1) == 0
print("   j_app =", sp.simplify(sp.expand(j_app)))
assert sp.simplify(j_app - (jb - 2 * c1 - 6 * c1 * qb + 12 * c1**2 - 6 * c2)) == 0
print("   => agrees with eq:jetgeneral of the manuscript. No hypothesis on the base.")

print("\n" + "=" * 78)
print("B) The sign of the shift, with no cone")
print("=" * 78)
print("   Def. 4.4 gives Delta strictly increasing and Delta(0)=1, so c_1 = sqrt(k) alpha")
print("   d_gamma' Delta|_0 >= 0 , and therefore")
print()
print("      q_app - q_base = -2 c_1 <= 0        for ANY base")
print()
print("   The identification can ONLY shift the inferred deceleration downwards.")
print("   For the result to be NEGATIVE one also needs q_base <= 0, and it is the cone")
print("   that gives q_base = 0 exactly.")

print("\n" + "=" * 78)
print("C) The finite-distance version, also without the cone")
print("=" * 78)
print("   with the identity envelope, the ratio of inferred to base distance is")
print("      d_app/d_base = F(d)/d = varphi(d) = Delta(d)^alpha")
print("   and Delta strictly increasing with Delta(0)=1 gives varphi(d) > 1 increasing:")
gk = float(sp.acos(sp.Rational(1, 2)))
import numpy as np
for D in [0.1, 0.3, 0.6, 0.9]:
    ph = (1.0 / (1.0 - (D / gk) ** 2))
    print("      d = %.2f -> varphi = %.4f" % (D, ph))
print("   a ratio d_app/d_base that GROWS with distance is exactly what a fitter")
print("   reads as acceleration. No property of the base enters.")

print("\n" + "=" * 78)
print("D) The boundary: what is lost without the cone")
print("=" * 78)
for item, verd in [("closedness of the leaves", "SURVIVES with inf_x vol(B(x,r)) > 0"),
                   ("radial machinery (Def. 4.2)", "needs ISOTROPY at the observer"),
                   ("q_app - q_base = -2c_1", "SURVIVES, no hypothesis on the base"),
                   ("q_sec < 0 at finite distance", "SURVIVES, it is Delta > 1"),
                   ("q_base = 0 , j_base = k - 1", "LOST: they come from the cone"),
                   ("k = 1", "LOST: it comes from the cone and the comparator"),
                   ("q_app = -2c_1 (the absolute sign)", "LOST: it needs q_base = 0")]:
    print("   %-34s %s" % (item, verd))
print()
print("   => the general version keeps the SIGN OF THE SHIFT and loses the NUMBERS.")
print("\nALL CHECKS PASSED.")
