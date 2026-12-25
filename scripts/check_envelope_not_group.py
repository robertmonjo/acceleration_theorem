"""Does the FULL map of the PRD 2018 variant (b) satisfy the group law?  No, and it must not.

Variant (b) is   F_b(gamma') = 2 arctan( gamma' Delta^alpha(x) / 2 ),   x = gamma'/gamma_k,
so the ratio F_b/gamma' is the distortion composed with an envelope.  Identifying the
distortion with the ratio F(gamma')/gamma' fails here: the object that obeys the group law is
the INNER factor Delta^alpha, not F_b/gamma'.

Checks:
  A. the inner factor is a one-parameter group; the full ratio is not (it even fails at alpha=0)
  B. the correct decomposition, and why the envelope cannot be absorbed
  C. the reduction c_2 = f(c_1) survives anyway, with the envelope in the constant
"""
import sympy as sp

g, gk, a, b_, u = sp.symbols("gamma gamma_k alpha beta u", positive=True)
x = g/gk
Din = (1 - x)**(-a)                      # inner distortion, the group
Fb = 2*sp.atan(g*Din/2)                  # variant (b) of the PRD 2018
Rb = sp.simplify(Fb/g)                   # the full ratio

print("=" * 88)
print("A. inner factor vs full ratio")
print("=" * 88)
inner_res = sp.simplify((1-x)**(-a)*(1-x)**(-b_) - (1-x)**(-(a+b_)))
print(f"  inner   Delta_a Delta_b - Delta_(a+b) = {inner_res}")
assert inner_res == 0                                   # the inner factor is a group
R0 = sp.simplify(Rb.subs(a, 0))
assert sp.limit(R0, g, 0) == 1
R0_mid = float(sp.N(R0.subs({g: sp.pi/6, gk: sp.pi/3})))
assert abs(R0_mid - 1) > 1e-3                           # no identity element in the full ratio
print(f"  full ratio at alpha = 0:  F_b/gamma' = {R0}")
print(f"     its limit as gamma' -> 0 : {sp.limit(R0, g, 0)}   (fine)")
print(f"     but at gamma' = gamma_k/2: {sp.simplify(R0.subs(g, gk/2))}")
print(f"     numerically with gamma_k = pi/3: {float(sp.N(R0.subs({g: sp.pi/6, gk: sp.pi/3}))):.9f}")
print("  => Delta_0 != 1 as a FUNCTION, so the identity element of the group is missing:")
print("     alpha -> F_b/gamma' is not a homomorphism at all, before any product is taken.")

num = {gk: sp.pi/3, g: sp.Float("0.4")}
lhs = sp.N(Rb.subs(a, sp.Float("0.3")).subs(num) * Rb.subs(a, sp.Float("0.5")).subs(num))
rhs = sp.N(Rb.subs(a, sp.Float("0.8")).subs(num))
print(f"\n  product test at gamma' = 0.4, gamma_k = pi/3, (alpha, beta) = (0.3, 0.5):")
print(f"     Delta_0.3 * Delta_0.5 = {float(lhs):.9f}")
print(f"     Delta_0.8             = {float(rhs):.9f}")
print(f"     residual              = {float(lhs - rhs):+.6e}   (zero only for the inner factor)")
assert abs(float(lhs - rhs)) > 1e-3                     # the full ratio is not a group

print()
print("=" * 88)
print("B. the correct decomposition")
print("=" * 88)
print("  F_b = W(gamma' Delta^alpha)  with  W(u) = 2 arctan(u/2),  W independent of alpha.")
print("  Hence   F_b/gamma' = Delta^alpha * E(gamma' Delta^alpha),   E(u) := W(u)/u,")
print("  and the second factor carries alpha through its ARGUMENT, so the product of two")
print("  members lands outside the family.  The envelope cannot be absorbed into g.")
E = sp.simplify(2*sp.atan(u/2)/u)
print(f"     E(u) = {E},   E(0) = {sp.limit(E, u, 0)},   E = 1 - u^2/12 + O(u^4)")
print(f"     series: {sp.series(E, u, 0, 5)}")
assert sp.limit(E, u, 0) == 1
assert sp.series(E, u, 0, 4).removeO().coeff(u, 2) == sp.Rational(-1, 12)

print()
print("=" * 88)
print("C. the one-parameter reduction survives regardless")
print("=" * 88)
for nm, F in [("(a) F = gamma' Delta^alpha", g*Din), ("(b) F = 2 arctan(gamma' Delta^alpha/2)", Fb)]:
    s = sp.series(F, g, 0, 4).removeO()
    c1 = sp.simplify(s.coeff(g, 2))
    c2 = sp.simplify(sp.expand(s.coeff(g, 3)))
    c2_from_c1 = sp.simplify(sp.expand(c2 - (c1**2/2 + c1/(2*gk))))
    print(f"  {nm}")
    print(f"     c_1 = {c1}")
    print(f"     c_2 = {c2}")
    print(f"     c_2 - [c_1^2/2 + c_1/(2 gamma_k)] = {c2_from_c1}   <- the envelope's constant w_3")
    assert sp.simplify(c1 - a/gk) == 0
    assert c2_from_c1 == (0 if nm.startswith("(a)") else sp.Rational(-1, 12))
print("\n  so both variants give the SAME curve c_2 = c_1^2/2 + c_1/(2 gamma_k) + w_3, differing")
print("  only in the alpha-independent constant: leading coefficient 1/2 and varrho = 1 come")
print("  from the inner group, w_3 from the envelope.  The reduction needs one parameter, not")
print("  the full ratio being a group.")

print()
print("=" * 88)
print("D. consequence")
print("=" * 88)
print("  Identifying the distortion with the ratio F(gamma')/gamma' conflates two objects.")
print("  For variant (a) they coincide; for variant (b), which is the one the PRD 2018")
print("  actually uses to remove the divergence, they do not.  The group law must be stated for")
print("  the inner distortion, with F = W(gamma' Delta_alpha) and W independent of alpha.")
print()
print("ALL CHECKS PASSED.")
