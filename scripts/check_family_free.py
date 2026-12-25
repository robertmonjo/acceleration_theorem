"""Audit of the derivation: is it independent of the families?

The requirement is to use neither PRD2018 nor CQG2023, but only the fundamental ideas,
as general as they can be made.

EVERYTHING is derived from scratch: the metric (which comes from the cone), a GENERIC
identification p(u) = u + c_1 u^2 + c_2 u^3, the Friedmann comparator expanded from its
own definitions,
and matched order by order.  No `omega_r`, no `alpha`, no `gamma_0`, no `eps`.

The concrete question: does the absence of radiation give a POINT or a CURVE in the jet
plane?
"""
import sympy as sp

z, T = sp.symbols("z T")
c1, c2 = sp.symbols("c_1 c_2", real=True)
Om, Or, OL = sp.symbols("Omega_m Omega_r Omega_Lambda", real=True)
N = 5

print("=" * 86)
print("1) the Friedmann comparator, from its own definitions")
print("=" * 86)
# H^2/H_0^2 = Om(1+z)^3 + Or(1+z)^4 + OL,  with Om+Or+OL = 1
H2 = Om*(1 + z)**3 + Or*(1 + z)**4 + OL
H = sp.sqrt(H2)
Hser = sp.series(H, z, 0, 3).removeO()
Hser = sp.simplify(sp.expand(Hser.subs(OL, 1 - Om - Or)))
print("  H(z)/H_0 = ", sp.simplify(sp.collect(sp.expand(Hser), z)))
h0 = sp.simplify(Hser.coeff(z, 0)); h1 = sp.simplify(Hser.coeff(z, 1)); h2 = sp.simplify(Hser.coeff(z, 2))
print(f"  order 0: {h0}")
print(f"  order 1: {sp.simplify(h1)}")
print(f"  order 2: {sp.simplify(h2)}")

print()
print("=" * 86)
print("2) the H inferred by the observer, from the generic jet")
print("=" * 86)
# the base distance derived from the metric: the optical distance D_M(z) = z - z^2/2 +
# (1/2 - k/6) z^3 + ... (Appendix A; check_qbase_of_k.py, check_optical_base.py), and
# D_app = D_M F(d)/d, whose jet in D_M is (c_1, c_2)
k = sp.Symbol("k", positive=True)
ub = z - z**2/2 + (sp.Rational(1, 2) - k/6)*z**3
p = lambda u: u + c1*u**2 + c2*u**3
uapp = sp.series(sp.expand(p(ub)), z, 0, 4).removeO()
Hhat = sp.expand(sp.series(1/sp.diff(uapp, z), z, 0, 3).removeO())
print("  D_M(z) = z - z^2/2 + (1/2 - k/6) z^3 + O(z^4)      (from the metric alone)")
print("  u_app = p(u_base),  H_hat = (du_app/dz)^-1")
print("  H_hat = 1 +", sp.simplify(Hhat.coeff(z, 1)), "z + (", sp.simplify(Hhat.coeff(z, 2)), ") z^2")
g1 = sp.simplify(Hhat.coeff(z, 1)); g2 = sp.simplify(Hhat.coeff(z, 2))

print()
print("=" * 86)
print("3) matching order by order: what comes out")
print("=" * 86)
sol = sp.solve([sp.Eq(g1, h1), sp.Eq(g2, h2)], [Om, Or], dict=True)
print(f"  solutions: {len(sol)}")
S = sol[0]
Om_e = sp.simplify(sp.expand(S[Om])); Or_e = sp.simplify(sp.expand(S[Or]))
print()
print("  Omega_m(c_1,c_2) =", Om_e)
print("  Omega_r(c_1,c_2) =", Or_e)
print()
print("  Checks:")
print("   - does Omega_m depend on c_2?", c2 in Om_e.free_symbols)
print("   - does Omega_r depend on c_2?", c2 in Or_e.free_symbols)
q_from = sp.simplify(sp.Rational(3,2)*Om_e + 2*Or_e - 1)
print("   - q = 3Om/2 + 2Or - 1 =", sp.simplify(q_from), " (should be -2 c_1)")
assert sp.simplify(q_from + 2*c1) == 0
print("     PASS: q = -2 c_1, the jet theorem, recovered with nothing imported.")
assert sp.expand(Om_e - (2 - 2*k/3 + 4*c2 - 8*c1**2)) == 0
assert sp.expand(Or_e - (6*c1**2 - c1 + (k - 2)/2 - 3*c2)) == 0

print()
print("=" * 86)
print("4) THE QUESTION: does the absence of radiation give a point or a curve?")
print("=" * 86)
print("  The model has no radiation sector  =>  Omega_r = 0:")
curve = sp.simplify(sp.solve(sp.Eq(Or_e, 0), c2)[0])
assert sp.expand(curve - (2*c1**2 - c1/3 + (k - 2)/6)) == 0
print(f"     c_2 = {sp.simplify(curve)}")
print()
print("  That is ONE equation in TWO unknowns: a CURVE in the (c_1, c_2) plane, not a point.")
print()
print("  And non-negativity Omega_r >= 0 gives a HALF-PLANE bounded by that curve, not a")
print("  tangency. The tangency of the parabola appears only once the jet has been reduced")
print("  to ONE parameter, and that reduction is what the FAMILY does.")
print()
print("=" * 86)
print("5) VERDICT")
print("=" * 86)
print("  The derivation of criticality is NOT independent of the families.")
print()
print("  What IS independent, and is derived from scratch here:")
print("    - D_M from the metric, and hence q_base = 0, j_base = k - 1;")
print("    - q_app = -2 c_1  and  j_app = k - 1 - 2c_1 + 12c_1^2 - 6c_2;")
print(f"    - Omega_r(c_1,c_2) = {Or_e};")
print(f"    - Omega_m(c_1,c_2) = {Om_e};")
print("    - and hence, with no radiation, the CURVE c_2 = 2c_1^2 - c_1/3 + (k-2)/6.")
print()
print("  What is NOT:")
print("    - the reduction of that curve to a POINT. The parabola in alpha from which the")
print("      tangency was read already carries a one-parameter parametrisation; with no")
print("      family, the locus is a curve and tangency makes no sense.")
print()
print("  So the honest statement is: the chain determines the jet up to a one-parameter")
print("  CURVE in the (c_1,c_2) plane, and picking a point on it needs further input.")
print("  That is more precise than saying 'criticality needs a principle'.")

print()
print("=" * 86)
print("6) and the curve, in observables")
print("=" * 86)
print("  With c_1 = -q_0/2 and c_2 from the jerk, the curve Omega_r = 0 is:")
japp = k - 1 - 2*c1 + 12*c1**2 - 6*c2
print(f"     j_app = {sp.simplify(japp.subs(c2, curve))}")
assert sp.simplify(japp.subs(c2, curve)) == 1
assert sp.expand(japp - (1 + 2*Or_e)) == 0          # with radiation, j_app = 1 + 2 Omega_r
print("  that is  j_app = 1  exactly: the curve IS the condition j_0 = 1.")
print("  (With radiation, j_app = 1 + 2 Omega_r.)")
print()
print("ALL CHECKS PASSED.")
