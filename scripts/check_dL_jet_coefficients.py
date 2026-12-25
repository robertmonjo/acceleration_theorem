# -*- coding: utf-8 -*-
"""Base and apparent d_L in powers of z, and what 2J_2/J_1 has to do with varrho = 2L_2/L_1.

d_L = (1+z) D_M  (Etherington reciprocity, valid in any spacetime).  The base distance is the
optical one, D_M = r'/sqrt(g00) = d + (1/2 - k/6) d^3 + ..., and after the identification
D_app = D_M F(d)/d, whose jet in D_M is (c_1, c_2):
    d_L = z + (1/2 + c_1) z^2 + (c_2 - k/6) z^3 + O(z^4).
"""
import sympy as sp

z, k, c1, c2, a, w3, vr = sp.symbols("z k c_1 c_2 alpha w_3 varrho", positive=True)
L1, L2 = sp.symbols("L_1 L_2")
gk = sp.symbols("gamma_k", positive=True)
N = 5

# ---- the base ------------------------------------------------------
d_arc = z - z**2 / 2 + 0 * z**3 + z**4 / 4 + (k / 24 - sp.Rational(1, 4)) * z**5   # eq:dbase
d_base = sp.expand(sp.series(d_arc + (sp.Rational(1, 2) - k / 6) * d_arc**3, z, 0, 4).removeO())
assert sp.expand(d_base - (z - z**2 / 2 + (sp.Rational(1, 2) - k / 6) * z**3)) == 0   # eq:dmz

print("=" * 78)
print("A) d_L of the BASE")
print("=" * 78)
dL_base = sp.expand(sp.series((1 + z) * d_base, z, 0, 4).removeO())
print("   d_L^base(z) =", sp.collect(dL_base, z))
J1, J2, J3 = [sp.simplify(dL_base.coeff(z, i)) for i in (1, 2, 3)]
print("   J_1 =", J1, "   J_2 =", J2, "   J_3 =", J3)
assert J1 == 1 and J2 == sp.Rational(1, 2)
assert sp.simplify(J3 + k / 6) == 0
print("   => d_L = z + z^2/2 - (k/6) z^3 + ...")
print("   and the standard comparator gives d_L = z + (1-q_0) z^2/2 , so")
print("      2J_2/J_1 =", sp.simplify(2 * J2 / J1), "= 1 - q_base  with q_base = 0.  ok")
assert sp.simplify(2 * J2 / J1 - 1) == 0

# ---- the apparent one -----------------------------------------------------------
print("\n" + "=" * 78)
print("B) APPARENT d_L: D_app = D_M + c_1 D_M^2 + c_2 D_M^3")
print("=" * 78)
F = lambda x: x + c1 * x**2 + c2 * x**3
d_app = sp.series(F(d_base), z, 0, 4).removeO()
dL_app = sp.expand(sp.series((1 + z) * d_app, z, 0, 4).removeO())
print("   d_L^app(z) =", sp.collect(sp.simplify(dL_app), z))
K1, K2, K3 = [sp.simplify(dL_app.coeff(z, i)) for i in (1, 2, 3)]
print("   J_1 =", K1)
print("   J_2 =", K2)
print("   J_3 =", K3)
assert sp.simplify(K2 - (sp.Rational(1, 2) + c1)) == 0
assert sp.simplify(K3 - (c2 - k / 6)) == 0
ratio = sp.simplify(2 * K2 / K1)
print("\n   2J_2/J_1 =", ratio, "  =  1 + 2c_1  =  1 - q_app   (q_app = -2c_1)")
assert sp.simplify(ratio - (1 + 2 * c1)) == 0

# ---- the relation with L_1 and L_2 -----------------------------------------------
print("\n" + "=" * 78)
print("C) What does varrho = 2L_2/L_1 have to do with it?")
print("=" * 78)
print("   log Delta^alpha(ghat) = L_1 ghat + L_2 ghat^2 + ... ,  ghat = gamma'/gamma_k")
print("   u = gamma' Delta^alpha = gamma'(1 + L_1 gamma'/gamma_k + ...)")
print("   so the second-order angular coefficient is L_1/gamma_k , and")
print("      c_1 = sqrt(k) L_1 / gamma_k")
print()
ratio_L = sp.simplify(ratio.subs(c1, sp.sqrt(k) * L1 / gk))
print("   2J_2/J_1 =", ratio_L)
print("\n   >>> So 2J_2/J_1 sees ONLY L_1.  It is NOT 2L_2/L_1. <<<")
print("   varrho is SECOND order information about Delta, and J_2 carries only the FIRST.")

print("\n" + "=" * 78)
print("D) Where varrho enters: in the THIRD coefficient")
print("=" * 78)
# the one-parameter reduction of the manuscript: c_2 = f(c_1)
f_c1 = c1**2 / 2 + sp.sqrt(k) * vr * c1 / (2 * gk) + k * w3
print("   The manuscript has  c_2 = f(c_1) = c_1^2/2 + sqrt(k) varrho c_1/(2 gamma_k) + k w_3")
K3_v = sp.simplify(K3.subs(c2, f_c1))
print("   J_3 with this =", sp.collect(sp.expand(K3_v), c1))
# invert for varrho
sol = sp.solve(sp.Eq(K3, K3_v.subs(vr, sp.Symbol("V"))), sp.Symbol("V"))
vr_of = sp.simplify(sp.solve(sp.Eq(c2, f_c1), vr)[0])
print("\n   inverting c_2 = f(c_1):")
print("      varrho = 2 gamma_k (c_2 - c_1^2/2 - k w_3) / (sqrt(k) c_1)")
print("   and (c_1, c_2) follow from (J_2, J_3):")
c1_from = sp.simplify(sp.solve(sp.Eq(2 * K2 / K1, sp.Symbol("R")), c1)[0])
print("      c_1 = (2J_2/J_1 - 1)/2 = -q_app/2")
c2_from = sp.simplify(sp.solve(sp.Eq(K3, sp.Symbol("T")), c2)[0])
print("      c_2 = (J_3 - ...)/(-6)  ->", sp.collect(sp.expand(c2_from), c1))

print("\n" + "=" * 78)
print("E) Verdict")
print("=" * 78)
print("   1. There IS a relation, but it is NOT 2J_2/J_1 <-> 2L_2/L_1.")
print("      2J_2/J_1 = 1 + 2 sqrt(k) L_1/gamma_k = 1 - q_app  : only L_1.")
print("   2. varrho = 2L_2/L_1 needs the THIRD coefficient J_3, and w_3 on top of it.")
print("      varrho = 2 gamma_k (c_2 - c_1^2/2 - k w_3)/(sqrt(k) c_1)")
print("   3. So (J_1,J_2,J_3) fix varrho ONLY if w_3 is known: the SAME")
print("      varrho <-> w_3 degeneracy the manuscript already carries.")
print("\nALL CHECKS PASSED.")
