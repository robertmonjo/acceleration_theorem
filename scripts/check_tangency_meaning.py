"""Does the double root mean anything geometrically, and can it be chosen naturally? And
does it really use only one parameter?

No: the class has TWO parameters. The double root does not "use one parameter": it FIXES
the envelope parameter `w_3`, by TANGENCY with the radiation-free locus, and then `alpha`,
and with it `c_1`, is determined.

Run:  python check_tangency_meaning.py
"""

import sympy as sp

a, w3, k = sp.symbols("alpha w_3 k", real=True)
gk = sp.acos(1 - k/2)

print(__doc__)
print("=" * 78)

# ================================================================ 1
print()
print("1. HOW MANY PARAMETERS THERE ARE")
print()
print("   jet plane: (c_1, c_2)  ->  TWO degrees of freedom")
print()
c1 = sp.sqrt(k)*a/gk
c2 = k*(a*(a+1)/(2*gk**2) + w3)        # projection + envelope
print("   the class has TWO of them, not one:")
print("     alpha (distortion of the projection):  c_1 = sqrt(k) alpha/gamma_k")
print("     w_3   (envelope):                   c_2 = k [alpha(alpha+1)/(2 gamma_k^2) + w_3]")
print()
print("   With (alpha, w_3) both free the class covers the WHOLE jet plane: no")
print("   prediction. Fixing `w_3`, the class is a CURVE parametrised by alpha.")

# ================================================================ 2
print()
print("=" * 78)
print()
print("2. THE TANGENCY FIXES `w_3`, NOT `alpha`")
print()
locus = 2*c1**2 - c1/3 + (k - 2)/6        # eq:locus, optical base (j_base = k - 1)
poly = sp.Poly(sp.expand(c2 - locus), a)
print("   imposing the radiation-free locus leaves a QUADRATIC IN alpha:")
for i, cf in enumerate(poly.all_coeffs()):
    print(f"     coef alpha^{poly.degree()-i}:  {sp.simplify(cf)}")

disc = sp.simplify(sp.discriminant(poly.as_expr(), a))
w3c = sp.simplify(sp.solve(sp.Eq(disc, 0), w3)[0])
print()
print(f"   TANGENCY (zero discriminant)  <=>  w_3 = {w3c}")
w3c1 = sp.simplify(w3c.subs(k, 1))
print(f"     at k=1:  w_3crit = {w3c1} = {float(w3c1):.9f}")
assert abs(float(w3c1) + 0.276232277) < 1e-9

al_c = sp.simplify(sp.solve(sp.Eq(sp.diff(poly.as_expr(), a), 0), a)[0])
c1_c = sp.simplify(c1.subs(a, al_c))
print(f"   and there  alpha = {al_c}   ->  at k=1: {float(al_c.subs(k,1)):.9f}")
print(f"            c_1   = {c1_c}   ->  at k=1: {float(c1_c.subs(k,1)):.9f}")
assert abs(float(c1_c.subs(k, 1)) - float(sp.Rational(1, 9) + 1/(2*sp.pi))) < 1e-12
print("   which is exactly  1/9 + 1/(2 pi).  CONFIRMED.")

# ================================================================ 3
print()
print("=" * 78)
print()
print("3. THE GEOMETRIC MEANING: `w_3crit` IS THE EXISTENCE THRESHOLD")
print()
d1 = sp.simplify(disc.subs(k, 1))
print(f"   {'w_3':>12} {'discriminant':>15} {'what happens':>40}")
print("   " + "-" * 70)
signs = []
for wv in [-0.35, -0.30, float(w3c1), -0.25, -0.20]:
    dv = float(d1.subs(w3, wv))
    signs.append(0 if abs(dv) <= 1e-12 else (1 if dv > 0 else -1))
    txt = ("the class DOES NOT REACH Omega_r = 0" if dv < -1e-12 else
           ("TANGENT: it touches at a single point" if abs(dv) <= 1e-12 else
            "crosses: two points, and between them Omega_r < 0"))
    print(f"   {wv:>12.6f} {dv:>15.3e} {txt:>40}")

assert signs == [-1, -1, 0, 1, 1]
print("""
   BELOW the critical value the class cannot represent a radiation-free universe: its
   curve does not meet the locus. EXACTLY at the critical value it touches at one point.
   ABOVE it the curve crosses, and between the two intersections there are members with
   NEGATIVE radiation.

   ==> `w_3crit` is the EXISTENCE THRESHOLD: the MINIMUM envelope distortion at which the
       class can represent the model. It is not an aesthetic preference nor a choice among
       admissible options: below it there are none.
""")

# ================================================================ 4
print("=" * 78)
print()
print("4. WHERE THE 5/18 COMES FROM")
print()
B = 2 + 3*sp.sqrt(k)/gk
print(f"   c_1(critical) = B/18  with  B = {B}")
print()
print(f"   {'k':>8} {'sqrt(k)/gamma_k':>17} {'B':>10} {'c_1 = B/18':>12} {'q_app':>11}")
print("   " + "-" * 62)
for kv in [sp.Rational(1, 100), sp.Rational(1, 2), 1, 2, 3]:
    rt = float((sp.sqrt(k)/gk).subs(k, kv)); Bv = float(B.subs(k, kv))
    print(f"   {float(kv):>8.4f} {rt:>17.6f} {Bv:>10.6f} {Bv/18:>12.6f} {-Bv/9:>11.6f}")
lim = sp.limit(sp.sqrt(k)/gk, k, 0, "+")
assert lim == 1
print()
print(f"   flat limit: sqrt(k)/gamma_k -> {lim}, so B -> 5 and c_1 -> 5/18 = {float(sp.Rational(5,18)):.9f}")
print("   **The 5/18 of the published relation alpha = (5/18) gamma_0 (1+eps) is the")
print(f"     critical value in the FLAT LIMIT.** At k=1 it is {float(c1_c.subs(k,1)):.6f}, 2.7% lower.")

print()
print("=" * 78)
print("""
SUMMARY

  * The class has TWO parameters: alpha (projection) and w_3 (envelope). With both free
    it covers the jet plane and predicts nothing.
  * The double root does NOT "use one parameter": it FIXES `w_3` by tangency with the
    radiation-free locus, and then `alpha` and `c_1` are determined.
  * The geometric meaning of the tangency is an EXISTENCE THRESHOLD, not a preference:
    below `w_3crit` the class cannot represent a radiation-free universe.
  * What remains assumed is ONLY the FORM of the class: that `c_2` splits additively into
    projection plus envelope, with `c_1` depending on the first alone.
""")
print("ALL ASSERTS PASSED")
