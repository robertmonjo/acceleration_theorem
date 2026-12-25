# -*- coding: utf-8 -*-
"""Delta^alpha in PLAIN powers of gamma' against the cumulants of its logarithm.

    Delta^alpha(gamma') = 1 + D_1 gamma' + D_2 gamma'^2 + ...     <- plain powers
    log Delta^alpha(ghat) = L_1 ghat + L_2 ghat^2 + ...            <- cumulants, ghat = gamma'/gamma_k
    varrho := 2 L_2 / L_1

Is there a relation between 2J_2/J_1 (from d_L) and 2L_2/L_1 (from Delta)?
And what about the plain analogue, 2D_2/D_1?
"""
import sympy as sp

g, gk, k, w3 = sp.symbols("gamma gamma_k k w_3", positive=True)
L1, L2, D1, D2 = sp.symbols("L_1 L_2 D_1 D_2")
vr = sp.symbols("varrho")

print("=" * 78)
print("A) From cumulants to plain powers: exponentiate")
print("=" * 78)
logD = L1 * (g / gk) + L2 * (g / gk)**2
Dexp = sp.series(sp.exp(logD), g, 0, 3).removeO()
print("   Delta^alpha =", sp.collect(sp.expand(Dexp), g))
d1 = sp.simplify(sp.expand(Dexp).coeff(g, 1))
d2 = sp.simplify(sp.expand(Dexp).coeff(g, 2))
print("   D_1 =", d1)
print("   D_2 =", d2, "   <- the L_1^2/2 comes from the exponential")
assert sp.simplify(d1 - L1 / gk) == 0
assert sp.simplify(d2 - (L2 / gk**2 + L1**2 / (2 * gk**2))) == 0

print("\n" + "=" * 78)
print("B) The relation between the two ratios")
print("=" * 78)
ratio_D = sp.simplify(2 * d2 / d1)
print("   2D_2/D_1 =", ratio_D)
target = vr / gk + d1
print("   varrho/gamma_k + D_1 =", sp.simplify(target.subs(vr, 2 * L2 / L1)))
assert sp.simplify(ratio_D - target.subs(vr, 2 * L2 / L1)) == 0
print()
print("   >>>  2D_2/D_1 = varrho/gamma_k + D_1  ,  that is")
print("   >>>  varrho = gamma_k ( 2D_2/D_1 - D_1 )")
print()
print("   The gap between the PLAIN ratio and the LOGARITHMIC one is exactly D_1,")
print("   and it comes from the L_1^2/2 term produced by exponentiating.")

print("\n" + "=" * 78)
print("C) The jets, in terms of D_1 and D_2")
print("=" * 78)
# u = gamma' Delta^alpha ; F(u) = u + w_3 u^3 ; then gamma' = sqrt(k) d
u = g * (1 + D1 * g + D2 * g**2)
Fu = sp.expand(sp.series(u + w3 * u**3, g, 0, 4).removeO())
d = sp.symbols("d", positive=True)
Fd = sp.expand(sp.simplify(Fu.subs(g, sp.sqrt(k) * d) / sp.sqrt(k)))
print("   F(d) =", sp.collect(Fd, d))
c1 = sp.simplify(Fd.coeff(d, 2))
c2 = sp.simplify(Fd.coeff(d, 3))
print("   c_1 =", c1, "      c_2 =", c2)
assert sp.simplify(c1 - sp.sqrt(k) * D1) == 0
assert sp.simplify(c2 - k * (D2 + w3)) == 0

print("\n" + "=" * 78)
print("D) The full chain: from the d_L coefficients to varrho")
print("=" * 78)
J2, J3 = sp.symbols("J_2 J_3")
# from check_dL_jet_coefficients.py, optical base:  J_2 = 1/2 + c_1 ,  J_3 = c_2 - k/6   (J_1 = 1)
D1_of_J = sp.simplify(sp.solve(sp.Eq(J2, sp.Rational(1, 2) + sp.sqrt(k) * D1), D1)[0])
D2_of_J = sp.simplify(sp.solve(sp.Eq(J3, -k / 6 + k * (D2 + w3)), D2)[0])
print("   D_1 =", D1_of_J, "   [from J_2]")
print("   D_2 =", D2_of_J, "   [from J_3, and it needs w_3]")
vr_of_J = sp.simplify(gk * (2 * D2_of_J / D1_of_J - D1_of_J))
print("\n   varrho = gamma_k(2D_2/D_1 - D_1) =")
print("      ", sp.simplify(vr_of_J))

print("\n" + "=" * 78)
print("E) Consistency with the manuscript reduction c_2 = f(c_1)")
print("=" * 78)
f_c1 = c1**2 / 2 + sp.sqrt(k) * vr * c1 / (2 * gk) + k * w3
f_sub = sp.simplify(f_c1.subs(vr, gk * (2 * D2 / D1 - D1)))
print("   f(c_1) with varrho substituted =", sp.simplify(sp.expand(f_sub)))
print("   c_2 direct                     =", sp.simplify(c2))
assert sp.simplify(f_sub - c2) == 0
print("   => IDENTICAL. The definition varrho = gamma_k(2D_2/D_1 - D_1) is EXACTLY")
print("      the one that turns the manuscript reduction c_2 = f(c_1) into an identity.")
print("\nALL CHECKS PASSED.")
