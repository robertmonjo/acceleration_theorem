# -*- coding: utf-8 -*-
"""Cumulants of the cone-dominated classes, and the numbers quoted around Proposition (finite).

The projection factor is a function of the proper time tau of the comoving line met by the past
light cone. By the synchronous form of the reconstruction (check_projected_metric.py) that time is
tau/tau0 = 1/(1+z) exactly, and log(1+z) = d + d^3/3 + O(d^5) with d = nu gamma', nu = k^{-1/2}:
there is no quadratic term along the cone.

A. perspective factor Delta = (1+zeta)/((tau/tau0) cos gamma' + zeta): c_1 = alpha/(1+zeta) for every k,
   varrho = sqrt(k) gamma_k [1 - zeta/(k(1+zeta))], which is gamma_k/(1+zeta) at k = 1 and equals 1 at
   zeta = gamma_k - 1; the local scheme (zeta = 1) has varrho = pi/6, as its small-angle form
   1/(1 - gamma'/2) does. The denominator stays positive on the whole chart for zeta >= 0 when k <= 2,
   since (tau/tau0) cos gamma' decreases to 0 only at the edge, so the projection from the centre
   (zeta = 0) is admissible; for k > 2 it turns negative beyond pi/2.
B. conformal chart times (tau0/tau)^s at k = 1: L_1 = gamma_k s and varrho = gamma_k/(6s).
C. the counterexample of Proposition (finite), Delta = (tau0/tau) cos^4 gamma' at k = 1, meets the
   hypotheses of Proposition (sign) and lies below one on 0.5275 < gamma' < 1.0357.
D. the power class with the pole on the edge carrying the arctan envelope at u0 = 2 has F(d) > d on
   the whole chart exactly when alpha > 0.038517; the artanh envelope with the value
   u* = 2.416113 of Monjo and Campoamor-Stursberg (2023) reaches d < 0.9014 (alpha = 1/2) and d < 0.7306 (alpha = 1).
E. Pantheon+ and DESI DR2 BAO differ by 1.83 sigma in Omega_m.
F. contrast: reading the factor in the ambient time t along the cone, log(t0/t) = gamma'/sqrt(k)
   - gamma'^2/(2k) + ... carries a quadratic term, and the perspective factor would have
   varrho = -gamma_k zeta/(1+zeta) at k = 1, with the same c_1.
"""
from scipy.optimize import brentq, minimize_scalar
import numpy as np
import mpmath as mp
import sympy as sp
from constants import OM_DESI_BAO, OM_PANTHEON, SIGMA_T_MCS2023, SIG_OM_DESI_BAO, SIG_OM_PANTHEON

mp.mp.dps = 30
g, k, ze, s = sp.symbols("gamma k zeta s", positive=True)
nu = 1/sp.sqrt(k)
gk = sp.acos(1 - k/2)
gk1 = sp.pi/3

def cumulants(D, kk=k, gkk=gk):
    L = sp.expand(sp.series(sp.log(D), g, 0, 3).removeO())
    L1, L2 = sp.simplify(L.coeff(g, 1)*gkk), sp.simplify(L.coeff(g, 2)*gkk**2)
    return L1, L2, sp.simplify(2*L2/L1)

print("A. perspective factor, tau/tau0 = 1/(1+z)")
inv = sp.exp(-(nu*g + (nu*g)**3/3))                 # 1/(1+z) along the cone, through gamma'^3
L1, L2, rho = cumulants((1 + ze)/(inv*sp.cos(g) + ze))
c1 = sp.simplify(sp.sqrt(k)*L1/gk)
print("   c_1 (alpha = 1) =", c1, ";  varrho =", rho)
assert sp.simplify(c1 - 1/(1 + ze)) == 0
assert sp.simplify(rho - sp.sqrt(k)*gk*(1 - ze/(k*(1 + ze)))) == 0
rho1 = sp.simplify(rho.subs(k, 1))
assert sp.simplify(rho1 - gk1/(1 + ze)) == 0
assert sp.simplify(sp.solve(sp.Eq(rho1, 1), ze)[0] - (gk1 - 1)) == 0
assert sp.simplify(rho1.subs(ze, 1) - sp.pi/6) == 0
_, _, rl = cumulants(1/(1 - g/2), 1, gk1)
assert sp.simplify(rl - sp.pi/6) == 0
print("   k = 1: varrho = gamma_k/(1+zeta); = 1 at zeta = gamma_k - 1; local scheme pi/6")
# at k = 1 the denominator is 1 - gamma' through third order, so the perspective factor is the power class
# with its pole at gamma' = 1 + zeta through O(gamma'^3)
inv1k = sp.exp(-(g + g**3/3))
den = sp.series(inv1k*sp.cos(g), g, 0, 4).removeO()
assert sp.expand(den - (1 - g)) == 0
diff = sp.series((1 + ze)/(inv1k*sp.cos(g) + ze) - 1/(1 - g/(1 + ze)), g, 0, 4).removeO()
assert sp.simplify(diff) == 0
# the projection from the centre, zeta = 0: varrho = gamma_k, c1* = 5/18, q = -5/9, Omega_m = 8/27 (Table varrho)
r0 = rho1.subs(ze, 0)
c1s0 = sp.Rational(1, 9) + r0/(6*gk1)
assert sp.simplify(r0 - gk1) == 0 and sp.simplify(c1s0 - sp.Rational(5, 18)) == 0
assert sp.simplify(sp.Rational(2, 3)*(1 - 2*c1s0) - sp.Rational(8, 27)) == 0
print("   k = 1: Delta = 1/(1 - gamma'/(1+zeta)) + O(gamma'^4); zeta = 0: varrho = pi/3, c1* = 5/18, Omega_m = 8/27")

def lnz(gam, kv=1):
    kv = mp.mpf(kv)
    f = lambda x: 1/(mp.sin(x) + mp.sqrt(kv)*mp.sqrt(1 - (1 - mp.cos(x))**2/kv))
    return mp.quad(f, [0, gam]) - mp.log(1 + 2*(mp.cos(gam) - 1)/kv)/2
for kv in (1, mp.mpf(3)/2, 2, 3):
    gkv = mp.acos(1 - mp.mpf(kv)/2)
    vals = [mp.cos(x)/mp.e**lnz(x, kv) for x in [gkv*j/300 for j in range(0, 300)]]
    mono = all(vals[j+1] < vals[j] for j in range(len(vals) - 1))
    print(f"   k = {mp.nstr(kv, 3)}: min of (tau/tau0) cos gamma' on the chart = {mp.nstr(min(vals), 5)}, decreasing: {mono}")
    if kv <= 2:
        assert min(vals) > 0 and mono
    else:
        assert min(vals) < 0

print("\nB. conformal chart times (tau0/tau)^s at k = 1")
inv1 = sp.exp(-(g + g**3/3))
L1, L2, rho = cumulants(sp.tan(g/2)/(g/2)*inv1**(-s), 1, gk1)
print("   L_1 =", L1, ",  varrho =", rho)
assert sp.simplify(L1 - gk1*s) == 0 and sp.simplify(rho - gk1/(6*s)) == 0

print("\nC. Proposition (finite): the counterexample (tau0/tau) cos^4 gamma'")
gk_n = mp.pi/3
Delta = lambda x: mp.e**lnz(x)*mp.cos(x)**4
# hypotheses: even on each slice, d Delta/d gamma' at 0 equals 1 > 0, decreasing in tau
L1c, _, _ = cumulants(inv1**(-1)*sp.cos(g)**4, 1, gk1)
assert sp.simplify(L1c/gk1 - 1) == 0
lo = mp.findroot(lambda x: Delta(x) - 1, (mp.mpf("0.4"), mp.mpf("0.7")), solver="bisect")
hi = mp.findroot(lambda x: Delta(x) - 1, (mp.mpf("1.0"), mp.mpf("1.045")), solver="bisect")
print("   Delta < 1 on (", mp.nstr(lo, 5), ",", mp.nstr(hi, 5), ")")
assert mp.nstr(lo, 4) == "0.5275" and mp.nstr(hi, 5) == "1.0357"
assert all(Delta(lo*j/40) > 1 for j in range(1, 40))
assert all(Delta(lo + (hi - lo)*j/40) < 1 for j in range(1, 40))
assert Delta(gk_n - mp.mpf("1e-6")) > 1

print("\nD. F(d) > d for the power class with an envelope, k = 1")
gkf = float(gk_n)
def excess(a):
    f = lambda x: 2*np.arctan(x*(1 - x/gkf)**(-a)/2)/x
    xs = np.linspace(1e-4, gkf - 1e-9, 200001)
    i = int(np.argmin(f(xs)[1:])) + 1
    r = minimize_scalar(f, bounds=(xs[i-1], xs[i+1]), method="bounded", options={"xatol": 1e-14})
    return r.fun - 1
a_star = brentq(excess, 0.02, 0.06, xtol=1e-12)
print(f"   arctan, u0 = 2: F(d) > d on the whole chart exactly when alpha > {a_star:.6f}")
assert abs(a_star - 0.038517) < 5e-7
ustar = mp.mpf(str(SIGMA_T_MCS2023))
for alpha, reach in ((mp.mpf(1)/2, "0.9014"), (1, "0.7306")):
    x = mp.re(mp.findroot(lambda x: x*(1 - x/gk_n)**(-alpha) - ustar, gk_n*0.8))
    print(f"   artanh, u* = {ustar}: alpha = {alpha}, d < {mp.nstr(x, 4)}")
    assert mp.nstr(x, 4) == reach

print("\nE. Pantheon+ against DESI DR2 BAO in Omega_m")
n = ((mp.mpf(str(OM_PANTHEON)) - mp.mpf(str(OM_DESI_BAO)))
     / mp.sqrt(mp.mpf(str(SIG_OM_PANTHEON))**2 + mp.mpf(str(SIG_OM_DESI_BAO))**2))
print("   separation =", mp.nstr(n, 4), "sigma")
assert abs(n - mp.mpf("1.830")) < 1e-3

print("\nF. contrast: the factor read in ambient time t along the cone, k = 1")
gt = sp.Symbol("gt", positive=True)
slope = -sp.cos(gt)/(sp.cos(gt)*(sp.sin(gt) + sp.sqrt(2*sp.cos(gt) - 1 + sp.sin(gt)**2)))
logt = sp.integrate(sp.series(slope, gt, 0, 5).removeO(), (gt, 0, g))
logt = sp.expand(sp.series(logt, g, 0, 4).removeO())
assert logt.coeff(g, 1) == -1 and logt.coeff(g, 2) == sp.Rational(1, 2)
L1, L2, rho = cumulants((1 + ze)/(sp.exp(logt)*sp.cos(g) + ze), 1, gk1)
print("   varrho =", rho, "; c_1 = alpha/(1+zeta) unchanged")
assert sp.simplify(rho + gk1*ze/(1 + ze)) == 0 and sp.simplify(L1/gk1 - 1/(1 + ze)) == 0
print("\nALL CHECKS PASSED.")
