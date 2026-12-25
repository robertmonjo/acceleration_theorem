"""The jet lemma and the attributed densities, every step.  (The Ricci part is in
check_ricci_base.py, which is slower.)
"""
import sympy as sp

z, c1, c2, q0, j0 = sp.symbols("z c_1 c_2 q_0 j_0")
k = sp.Symbol("k", positive=True)
Om, Or, OL = sp.symbols("Omega_m Omega_r Omega_Lambda")

cosmog = z - (1 + q0)/2*z**2 + (2 + 4*q0 + 3*q0**2 - j0)/6*z**3   # appendix A

print("=" * 86)
print("B. the jet lemma")
print("=" * 86)
# the base distance is the optical one, D_M(z) = z - z^2/2 + (1/2 - k/6) z^3 + O(z^4),
# and D_app = D_M F(d)/d has jet (c_1, c_2) in D_M
ub = z - z**2/2 + (sp.Rational(1, 2) - k/6)*z**3
uapp = sp.expand(sp.series(ub + c1*ub**2 + c2*ub**3, z, 0, 4).removeO())
print(f"  D_M   = z - z^2/2 + (1/2 - k/6) z^3 + O(z^4)")
print(f"  D_app = D_M + c_1 D_M^2 + c_2 D_M^3 = {uapp}")
bq = sp.solve([sp.Eq(ub.coeff(z, 2), cosmog.coeff(z, 2)), sp.Eq(ub.coeff(z, 3), cosmog.coeff(z, 3))],
              [q0, j0], dict=True)[0]
print(f"  base: q_base = {bq[q0]}, j_base = {sp.simplify(bq[j0])}")
assert bq[q0] == 0 and sp.simplify(bq[j0] - (k - 1)) == 0
k2, k3 = sp.simplify(uapp.coeff(z, 2)), sp.simplify(uapp.coeff(z, 3))
print(f"     z^2 : {k2}        z^3 : {k3}")
sol = sp.solve([sp.Eq(k2, cosmog.coeff(z, 2)), sp.Eq(k3, cosmog.coeff(z, 3))], [q0, j0], dict=True)[0]
print(f"\n  q_app = {sp.simplify(sol[q0])}")
print(f"  j_app = {sp.expand(sol[j0])}")
ok = sp.simplify(sol[q0] + 2*c1) == 0 and sp.simplify(sol[j0] - (k - 1 - 2*c1 + 12*c1**2 - 6*c2)) == 0
print(f"  matches the stated forms: {ok}")
assert ok

print()
print("=" * 86)
print("C. the densities attributed by the comparator")
print("=" * 86)
Happ = sp.expand(sp.series(1/sp.diff(uapp, z), z, 0, 3).removeO())
print(f"  H_app = (du_app/dz)^-1")
print(f"     z^1 : {sp.simplify(Happ.coeff(z,1))}")
print(f"     z^2 : {sp.expand(Happ.coeff(z,2))}")
Hc = sp.sqrt(Om*(1 + z)**3 + Or*(1 + z)**4 + (1 - Om - Or))
Hc = sp.expand(sp.series(Hc, z, 0, 3).removeO())
print(f"  comparator with Omega_Lambda = 1 - Omega_m - Omega_r:")
print(f"     z^1 : {sp.simplify(Hc.coeff(z,1))}")
print(f"     z^2 : {sp.simplify(Hc.coeff(z,2))}")
sd = sp.solve([sp.Eq(sp.simplify(Happ.coeff(z, 1)), sp.simplify(Hc.coeff(z, 1))),
               sp.Eq(sp.simplify(Happ.coeff(z, 2)), sp.simplify(Hc.coeff(z, 2)))],
              [Om, Or], dict=True)[0]
print(f"\n  Omega_m = {sp.expand(sd[Om])}")
print(f"  Omega_r = {sp.expand(sd[Or])}")
print(f"  Omega_L = {sp.expand(1 - sd[Om] - sd[Or])}")
ok2 = (sp.simplify(sd[Om] - (2 - 2*k/3 + 4*c2 - 8*c1**2)) == 0 and
       sp.simplify(sd[Or] - (6*c1**2 - c1 + (k - 2)/2 - 3*c2)) == 0 and
       sp.simplify(1 - sd[Om] - sd[Or] - (2*c1**2 + c1 - c2 + k/6)) == 0)
print(f"  matches the stated forms: {ok2}")
assert ok2

print()
print("=" * 86)
print("C2. the radiation-free locus and the attributed radiation")
print("=" * 86)
loc = sp.solve(sp.Eq(sd[Or], 0), c2)[0]
print(f"  Omega_r = 0  <=>  c_2 = {sp.expand(loc)}        [the locus l(c_1)]")
print(f"  and Omega_m there = {sp.simplify(sp.expand(sd[Om].subs(c2, loc)))} = (2/3)(1 - 2c_1)")
print(f"  with q_app = -2c_1 this is Omega_m = (2/3)(1 + q_app): "
      f"{sp.simplify(sd[Om].subs(c2, loc) - sp.Rational(2,3)*(1 - 2*c1)) == 0}")
print(f"\n  attributed radiation as a distance from the locus: Omega_r = 3[l(c_1) - c_2] ? "
      f"{sp.simplify(sd[Or] - 3*(loc - c2)) == 0}")
assert sp.expand(loc - (2*c1**2 - c1/3 + (k - 2)/6)) == 0
assert sp.simplify(sd[Om].subs(c2, loc) - sp.Rational(2, 3)*(1 - 2*c1)) == 0
assert sp.simplify(sd[Or] - 3*(loc - c2)) == 0
assert sp.simplify(sol[j0].subs(c2, loc)) == 1                 # j_app = 1 on the locus
print()
print("ALL CHECKS PASSED.")
