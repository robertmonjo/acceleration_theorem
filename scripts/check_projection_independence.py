"""Which attributed densities are free of the choice of projection, and which are not.

The attributed densities are functions of the jet (c_1, c_2).  Within the class F = W(gamma' Lambda^s)
the second coefficient is c_2 = c_1^2/2 + (sqrt(k) varrho / 2 gamma_k) c_1 + k w_3, so a density
written in terms of (c_1, c_2) generally carries the projection parameters varrho and w_3.  This
script separates what survives that dependence from what does not.
"""
import sympy as sp

c1, c2, k, w3, rho, q = sp.symbols("c_1 c_2 k w_3 varrho q_app", real=True)
gk = sp.acos(1 - k/2)

Om = 2 - 2*k/3 + 4*c2 - 8*c1**2                       # eq:densities, optical base
Or = 6*c1**2 - c1 + (k - 2)/2 - 3*c2
Ol = 1 - Om - Or
cls = c1**2/2 + sp.sqrt(k)*rho/(2*gk)*c1 + k*w3       # eq:fclass

print("=" * 88)
print("A. in general the densities do depend on the projection")
print("=" * 88)
for nm, e in [("Omega_m", Om), ("Omega_r", Or), ("Omega_Lambda", Ol)]:
    v = sp.expand(e.subs(c2, cls))
    car = sorted(str(x) for x in v.free_symbols & {rho, w3})
    print(f"  {nm:<13} = {v}")
    print(f"  {'':13}   carries {car if car else 'no projection parameter'}")
assert {rho, w3} <= sp.expand(Om.subs(c2, cls)).free_symbols
assert {rho, w3} <= sp.expand(Ol.subs(c2, cls)).free_symbols

print()
print("=" * 88)
print("B. on the radiation-free locus they collapse to functions of q_app alone")
print("=" * 88)
locus = sp.solve(sp.Eq(Or, 0), c2)[0]                 # eq:locus
print(f"  Omega_r = 0  =>  c_2 = {sp.nsimplify(locus)}")
Om_l = sp.simplify(Om.subs(c2, locus))
Ol_l = sp.simplify(Ol.subs(c2, locus))
print(f"  Omega_m      = {sp.factor(Om_l)}")
print(f"  Omega_Lambda = {sp.factor(Ol_l)}")
for nm, e in [("Omega_m", Om_l), ("Omega_Lambda", Ol_l)]:
    left = e.free_symbols & {rho, w3, k}
    print(f"  {nm:<13} still contains {sorted(str(x) for x in left) if left else 'nothing but c_1'}")
    assert not left, f"{nm} kept a projection or curvature parameter"

# rewrite in the observable, q_app = -2 c_1
Om_q = sp.simplify(Om_l.subs(c1, -q/2))
Ol_q = sp.simplify(Ol_l.subs(c1, -q/2))
print()
print(f"  in terms of the observable q_app = -2 c_1:")
print(f"     Omega_m      = {sp.nsimplify(sp.factor(Om_q))}")
print(f"     Omega_Lambda = {sp.nsimplify(sp.factor(Ol_q))}")
assert sp.simplify(Om_q - sp.Rational(2, 3)*(1 + q)) == 0
assert sp.simplify(Ol_q - (1 - 2*q)/3) == 0
assert sp.simplify(Om_q + Ol_q - 1) == 0
print("     they sum to one identically, as Omega_r = 0 requires.")

print()
print("=" * 88)
print("C. the relation is free of the projection; the number is not")
print("=" * 88)
c1star = sp.Rational(1, 9) + sp.sqrt(k)*rho/(6*gk)    # eq:crit
print(f"  {'varrho':>8} | {'c_1*':>12} | {'q_app':>12} | {'Omega_m':>10} | {'Omega_Lambda':>12}")
for rv in [sp.Rational(1, 2), 1, sp.Rational(3, 2), 2]:
    sub = {k: 1, rho: rv}
    cv = c1star.subs(sub)
    qv = -2*cv
    print(f"  {float(rv):>8.2f} | {float(cv):>12.9f} | {float(qv):>12.9f} | "
          f"{float(Om_l.subs(c1, cv)):>10.6f} | {float(Ol_l.subs(c1, cv)):>12.6f}")
print("  Every row satisfies Omega_m = 2(1+q_app)/3 exactly; the row that is chosen does not")
print("  follow from the theorem, because c_1* still contains varrho.")
for rv in [sp.Rational(1, 2), 1, 2]:
    cv = c1star.subs({k: 1, rho: rv})
    assert sp.simplify(Om_l.subs(c1, cv) - sp.Rational(2, 3)*(1 - 2*cv)) == 0

print()
print("=" * 88)
print("D. verdict")
print("=" * 88)
print("  Projection-free: the two relations")
print("      Omega_m = 2(1 + q_app)/3 ,      Omega_Lambda = (1 - 2 q_app)/3 ,")
print("  which hold for every s, every varrho, every w_3 and every member of the class, given")
print("  the radiation-free bridge Omega_r = 0.  They contain no free parameter and are therefore")
print("  the testable content: one observable in, two densities out.")
print("  Projection-dependent: the numerical values, because selecting c_1 needs varrho.")
print("  At k = 1 and varrho = 1 the tangency point gives Omega_m = 0.306312 and")
print("  Omega_Lambda = 0.693688, but varrho = 1 is a property of the projection, not a result.")
print()
print("ALL CHECKS PASSED.")
