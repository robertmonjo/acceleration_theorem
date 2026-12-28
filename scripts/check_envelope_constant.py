"""Which constant does the envelope contribute to f(c_1): k w_3 or k w_3/gamma_k^2 ?

With W(xi) = xi + w_3 xi^3 and xi = gamma' Delta, the two candidate constants in eq:fclass are
k w_3/gamma_k^2 and k w_3; omega_r = 1/2 - 3k w_3 (comoving arc as base, the convention of the
PRD 2018) corresponds to k w_3.  The two cannot both hold.  Expanding the series settles it.

Part D gives the critical value of w_3 with the comoving arc d as base (j = 2) and with the
optical base D_M of the theorem (j_base = k - 1); they differ by (3 - k)/(6k).
"""
import sympy as sp

g, gk, k, w3, a1, a2 = sp.symbols("gamma gamma_k k w_3 a_1 a_2", real=True)

# Delta with its angular coefficients, and the envelope applied to xi = gamma' Delta
D = 1 + a1*g + a2*g**2
F = sp.expand(sp.series(g*D + w3*(g*D)**3, g, 0, 4).removeO())
c1h = sp.simplify(F.coeff(g, 2))
c2h = sp.simplify(F.coeff(g, 3))
print("=" * 78)
print("A. the jet of F = W(gamma' Delta), with W(xi) = xi + w_3 xi^3")
print("=" * 78)
print(f"  F      = {F}")
print(f"  c_1^ang = {c1h}")
print(f"  c_2^ang = {c2h}        <- the envelope enters as +w_3, with no gamma_k")
assert sp.simplify(c2h - (a2 + w3)) == 0

print()
print("=" * 78)
print("B. in distance units, d = gamma'/sqrt(k)")
print("=" * 78)
c1 = sp.sqrt(k)*c1h
c2 = k*c2h
print(f"  c_1 = sqrt(k) c_1^ang = {sp.simplify(c1)}")
print(f"  c_2 = k c_2^ang       = {sp.simplify(c2)}")
print(f"  so the term coming from the envelope is  k w_3,  not  k w_3/gamma_k^2")
assert sp.simplify(sp.diff(c2, w3) - k) == 0

print()
print("=" * 78)
print("C. check against variant (b) of PRD 2018, at k = 1")
print("=" * 78)
A = sp.Float("0.2830219501")
gk1 = sp.pi/3
x = g/gk1
Dpow = (1 - x)**(-A)
for nm, expr, w3v in [("(a) no envelope", g*Dpow, 0),
                      ("(b) with arctan, w_3 = -1/12", g*Dpow + sp.Rational(-1,12)*(g*Dpow)**3,
                       sp.Rational(-1,12))]:
    ser = sp.series(expr, g, 0, 4).removeO()
    c2v = float(sp.N(ser.coeff(g, 3)))
    print(f"  {nm:<30} c_2 = {c2v:.6f}")
print(f"  difference between (b) and (a): {float(sp.N(sp.Rational(-1,12))):.6f} = w_3")
print(f"  were the constant k w_3/gamma_k^2 it would be {float(sp.N(sp.Rational(-1,12)/gk1**2)):.6f}, which it is NOT")

print()
print("=" * 78)
print("D. and the critical value")
print("=" * 78)
kk, rr = sp.symbols("k varrho", positive=True)
gkk = sp.acos(1 - kk / 2)
w3crit = 4 / (27 * kk) - rr / (18 * gkk * sp.sqrt(kk)) - rr**2 / (24 * gkk**2)
print("  with the comoving arc as base (j = 2):")
print("  w_3crit = 4/(27k) - varrho/(18 gamma_k sqrt(k)) - varrho^2/(24 gamma_k^2),")
print("  which is what must be added to c_2 to land on the locus: this too requires const = k w_3.")
print(f"  at k = 1 and varrho = 1 it is {float(sp.N(w3crit.subs({kk: 1, rr: 1}))):.10f}")

c1v = sp.Float("0.2702660542")
c2_delta = sp.Float("0.1655644055")
locus = 2*c1v**2 - c1v/3 + sp.Rational(1, 6)
print(f"  c_2(Delta alone) = {float(c2_delta):.7f},  locus = {float(locus):.7f},  "
      f"difference = {float(locus - c2_delta):.7f}")

# the formula is evaluated, not compared with a quoted literal, so that a wrong formula
# which happens to agree at k = 1 and varrho = 1 cannot pass
w3crit_1 = sp.N(w3crit.subs({kk: 1, rr: 1}), 20)
assert abs(float(locus - c2_delta) - float(w3crit_1)) < 1e-9

# and the scaling itself is checked, which is what the printed line claims
print()
print("  the scaling in k, away from k = 1, where k w_3 and k w_3/gamma_k^2 give the same value:")
print("      %-8s %-16s %s" % ("k", "w_3crit", "(varrho = 1)"))
for kv in (sp.Integer(1), sp.Rational(3, 2), sp.Integer(2)):
    print("      %-8s %-16.10f" % (kv, float(sp.N(w3crit.subs({kk: kv, rr: 1})))))
wrong = 4 / (27 * kk) - sp.sqrt(kk) / (18 * gkk) - kk / (24 * gkk**2)
assert sp.simplify(w3crit.subs(rr, 1) - wrong) != 0, "the two must differ off k = 1"
assert abs(float(sp.N((w3crit.subs(rr, 1) - wrong).subs(kk, 2)))) > 1e-3

# the optical base of the theorem, j_base = k - 1: the locus moves down by (3 - k)/6
varpi = 2 + 3*sp.sqrt(kk)*rr/gkk
w3crit_opt = ((kk - 2)/6 - varpi**2/216)/kk
assert sp.simplify(w3crit - w3crit_opt - (3 - kk)/(6*kk)) == 0
locus_opt = 2*c1v**2 - c1v/3 + sp.Rational(1 - 2, 6)
w3o = float(sp.N(w3crit_opt.subs({kk: 1, rr: 1})))
assert abs(float(locus_opt - c2_delta) - w3o) < 1e-9
assert abs(w3o + 0.276232) < 1e-6
print()
print(f"  with the optical base D_M (j_base = k - 1), w_3crit = ((k-2)/6 - varpi^2/216)/k,")
print(f"  at k = 1 and varrho = 1: {w3o:.10f}")
print()
print("ALL CHECKS PASSED.")
