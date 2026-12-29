# -*- coding: utf-8 -*-
"""The apparent-acceleration theorem needs no particular k, and the attributed densities neither.

A. The reconstruction, Eq. (metricangle), with g_00 = 1 + 2(cos(gamma') - 1)/k, is Lorentzian on the whole chart
   [0, gamma_k), gamma_k = arccos(1 - k/2), for every k in [1, 4). The (t, gamma') block has determinant
   -(1/k)(1 - (1 - cos(gamma'))^2/k), negative where 1 - cos(gamma') < sqrt(k), and at the edge
   1 - cos(gamma_k) = k/2 < sqrt(k) exactly when k < 4.
B. The comoving arc is d(z) = z - z^2/2 + 0 z^3 + z^4/4 + (k/24 - 1/4) z^5 + ..., with q = 0 and
   j = 2; the base distance, the optical one D_M = r'/sqrt(g00), is
   D_M(z) = z - z^2/2 + (1/2 - k/6) z^3 + ..., so q_base = 0 and j_base = k - 1 for every k,
   on the whole range 1 <= k < 4.
C. The densities attributed through order z^2 carry k only through j_base:
   Omega_m = 2 - 2k/3 + 4 c_2 - 8 c_1^2 and Omega_r = 6 c_1^2 - c_1 + (k-2)/2 - 3 c_2 for every k,
   while the radiation-free relation Omega_m = 2(1 + q_app)/3 and j_app = 1 do not depend on k.
"""
import sympy as sp

g, k, z, u = sp.symbols("gamma k z u", positive=True)
c1, c2, Om, Or = sp.symbols("c_1 c_2 Omega_m Omega_r")

print("A. the chart")
b = sp.cos(g)
g00 = 1 + 2*(b - 1)/k
# (t, gamma') block of Eq. (metricangle) at t = t0: g_tt = g00, g_tgamma = -nu^2 sin(gamma), g_gammagamma = -nu^2
detblock = sp.simplify(-g00/k - sp.sin(g)**2/k**2)
assert sp.simplify(detblock + (1 - (1 - b)**2/k)/k) == 0
for kv in (1, 1.5, 2, 2.5, 3, 3.9):
    ends = sp.acos(1 - sp.Rational(kv).limit_denominator(100)/2)
    grid = [float(ends)*j/400 for j in range(1, 400)]
    ok_g00 = all(float(g00.subs({k: kv, g: x})) > 0 for x in grid)
    ok_det = all(float(detblock.subs({k: kv, g: x})) < 0 for x in grid)
    print(f"   k={kv:<4}  chart edge gamma={float(ends):.4f}  g00>0: {ok_g00}  Lorentzian: {ok_det}")
    assert ok_g00 and ok_det
    assert abs(float(g00.subs({k: kv, g: ends}))) < 1e-12
    assert kv/2 < kv**0.5
print("   g00 vanishes at the edge, and 1 - cos(gamma_k) = k/2 < sqrt(k) for 1 <= k < 4")

print("\nB. the base series for general k")
nu = 1/sp.sqrt(k)
gt = sp.Symbol("gt", positive=True)
integrand = nu/(nu*sp.sin(gt) + sp.sqrt(1 - (1 - sp.cos(gt))**2/k))
N = 7
ser = sp.series(integrand, gt, 0, N).removeO()
logz = sp.integrate(ser, (gt, 0, g)) - sp.Rational(1, 2)*sp.log(1 + 2*(sp.cos(g) - 1)/k)
logz = sp.series(logz, g, 0, N).removeO()
logz_d = sp.expand(sp.series(logz.subs(g, u*sp.sqrt(k)), u, 0, N).removeO())   # d = nu gamma'
zz = sp.series(sp.exp(logz_d) - 1, u, 0, N).removeO()
# invert z(u)
a = sp.symbols("a2:7")
inv = z + sum(a[i]*z**(i+2) for i in range(5))
eqs = sp.Poly(sp.series(zz.subs(u, inv), z, 0, N).removeO() - z, z).all_coeffs()[::-1]
sol = sp.solve([e for e in eqs[2:7]], a, dict=True)[0]
dbase = sp.expand(inv.subs(sol))
coeffs = [sp.simplify(dbase.coeff(z, n)) for n in range(1, 6)]
print("   d_base(z) coefficients z^1..z^5:", coeffs)
assert coeffs[:4] == [1, sp.Rational(-1, 2), 0, sp.Rational(1, 4)]
assert sp.simplify(coeffs[4] - (k/24 - sp.Rational(1, 4))) == 0
q0, j0 = sp.symbols("q_0 j_0")
qb = sp.solve(sp.Eq(-(1 + q0)/2, coeffs[1]), q0)[0]
jb = sp.solve(sp.Eq((2 + 4*qb + 3*qb**2 - j0)/6, coeffs[2]), j0)[0]
print("   arc d(z): q =", qb, ", j =", jb, "  (no k)")
assert qb == 0 and jb == 2
# the optical base D_M = r'/sqrt(g00), r' = nu sin(gamma'), gamma' = sqrt(k) d
DM_u = sp.series(nu*sp.sin(u*sp.sqrt(k))/sp.sqrt(1 + 2*(sp.cos(u*sp.sqrt(k)) - 1)/k), u, 0, 5).removeO()
DM = sp.expand(sp.series(sp.expand(DM_u).subs(u, dbase), z, 0, 4).removeO())
print("   D_M(z) =", DM)
assert sp.expand(DM - (z - z**2/2 + (sp.Rational(1, 2) - k/6)*z**3)) == 0
qb = sp.solve(sp.Eq(-(1 + q0)/2, DM.coeff(z, 2)), q0)[0]
jb = sp.solve(sp.Eq((2 + 4*qb + 3*qb**2 - j0)/6, DM.coeff(z, 3)), j0)[0]
print("   optical base: q_base =", qb, ", j_base =", jb)
assert qb == 0 and sp.simplify(jb - (k - 1)) == 0

print("\nC. the attributed densities")
d_app = sp.expand(DM + c1*DM**2 + c2*DM**3)
d_app = sum(sp.expand(d_app).coeff(z, n)*z**n for n in range(1, 4))
Happ = sp.series(1/sp.diff(d_app, z), z, 0, 3).removeO()
Hcmp = sp.series(sp.sqrt(Om*(1 + z)**3 + Or*(1 + z)**4 + 1 - Om - Or), z, 0, 3).removeO()
sol = sp.solve([sp.Eq(Happ.coeff(z, 1), Hcmp.coeff(z, 1)), sp.Eq(Happ.coeff(z, 2), Hcmp.coeff(z, 2))], [Om, Or], dict=True)
sol = [s_ for s_ in sol if sp.simplify(s_[Om] - (2 - 2*k/3 + 4*c2 - 8*c1**2)) == 0]
assert sol, "density formula not recovered"
s_ = sol[0]
print("   Omega_m =", sp.expand(s_[Om]), ",  Omega_r =", sp.expand(s_[Or]))
assert sp.simplify(s_[Or] - (6*c1**2 - c1 + (k - 2)/2 - 3*c2)) == 0
loc = sp.solve(sp.Eq(s_[Or], 0), c2)[0]
assert sp.simplify(s_[Om].subs(c2, loc) - sp.Rational(2, 3)*(1 - 2*c1)) == 0
assert not sp.simplify(s_[Om].subs(c2, loc)).has(k)
print("   on the radiation-free locus, Omega_m = 2(1 - 2c_1)/3 for every k")
print("\nALL CHECKS PASSED.")
