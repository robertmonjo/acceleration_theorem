"""The exact inverse problem in the arc base, at k = 1.

With the arc as base the inferred distance is D_app = p(d), d = gamma' at k = 1, and requiring it to
equal the comoving distance D_*(z) = int_0^z dz'/H_* of a flat Friedmann H_* with Omega_m = 0.306192
at every redshift fixes the identification pointwise: p(gamma') = Phi(gamma') := D_*(z(gamma')).
The identification is p = W(gamma' Delta^alpha(gamma')) with Delta = (1 - gamma'/gamma_k)^(-1) and an
increasing envelope W, so the position-dependent exponent is alpha = ln(W^{-1}(Phi)/gamma')/L with
L = -ln(1 - gamma'/gamma_k).

A. The series of alpha(gamma') with the envelope W(u) = u + w_3 u^3 + w_5 u^5 and the cubic coefficient
   w_3 = (32 pi^2 - 36 pi - 81)/(216 pi^2) of the double root in this base: alpha_0, alpha_1, alpha_2,
   and the closed form of alpha_1 as a function of Omega_m.
B. The right-hand side Xi of gamma'^2 alpha' = Xi(gamma', alpha): Xi(0, alpha) = 0, its first
   gamma'-derivative at the observer and the mixed derivative that decides local linear rigidity.
C. Admissibility over the whole chart: Phi stays finite at the edge, Phi(gamma_k) = D_*(infinity), so
   alpha > 0 exactly where W(gamma') < Phi(gamma'); the largest w_5 for which this holds on the whole
   chart (binding inside the chart, at z = 4.05), and the artanh envelope of the double root, for which alpha > 0 everywhere and tends to zero
   at the edge while gamma' Delta^alpha stays below u_star.
D. Uniqueness: the solutions of the differential form are W(gamma' Delta^alpha) = Phi + C, one alpha_C
   for each constant C; alpha_C - alpha_0 behaves like C gamma_k/gamma'^2, so C = 0 is the only solution
   bounded at the observer, and that one is analytic there.
"""
import warnings
import numpy as np
import sympy as sp
from scipy.integrate import quad, IntegrationWarning
from scipy.optimize import brentq, minimize_scalar
from constants import OM_PRD2018
warnings.simplefilter('ignore', IntegrationWarning)

GK = np.pi/3
OMF = OM_PRD2018
USTAR = 6*np.pi*np.sqrt(2)/np.sqrt(32*np.pi**2 - 36*np.pi - 81)
W3 = (32*np.pi**2 - 36*np.pi - 81)/(216*np.pi**2)
assert abs(USTAR - 2.41611332) < 1e-8 and abs(W3 - 1/(3*USTAR**2)) < 1e-15 and round(W3, 6) == 0.057101

print("=" * 90)
print("A. the series of the position-dependent exponent")
print("=" * 90)
g, x, zz = sp.symbols("gamma x z")
OmS = sp.Symbol("Omega_m")
OMV = sp.Rational(str(OM_PRD2018))
N = 6
gk = sp.pi/3
h = 1/(sp.sin(x) + sp.sqrt(1 - (1 - sp.cos(x))**2))
g00 = 2*sp.cos(g) - 1
lnz_s = sp.series(sp.integrate(sp.series(h, x, 0, N + 1).removeO(), (x, 0, g)) - sp.log(g00)/2, g, 0, N + 1).removeO()
zg = sp.series(sp.exp(lnz_s) - 1, g, 0, N).removeO()
Dsz = sp.integrate(sp.series(1/sp.sqrt(OmS*(1 + x)**3 + 1 - OmS), x, 0, N).removeO(), (x, 0, zz))
Phi = sp.expand(sp.series(Dsz.subs(zz, zg), g, 0, N).removeO())   # W(s) = Phi(gamma')
w3, w5, a = sp.symbols("w_3 w_5 alpha")
s_of = sp.expand(sp.series(Phi - w3*Phi**3 + (3*w3**2 - w5)*Phi**5, g, 0, N).removeO())
num = sp.series(sp.log(s_of/g), g, 0, N - 1).removeO()
den = sp.series(sp.log(1 - g/gk), g, 0, N).removeO()
aser = sp.expand(sp.series(-num/den, g, 0, 3).removeO())
a0s, a1s, a2s = (sp.simplify(aser.coeff(g, i)) for i in range(3))
assert w5 not in a2s.free_symbols
w3crit = (32*sp.pi**2 - 36*sp.pi - 81)/(216*sp.pi**2)
OmCrit = sp.Rational(14, 27) - 2/(3*sp.pi)
# alpha_1 at the critical w_3 is a perfect square in Omega_m - Omega_crit, as in the optical base
a1c = sp.expand(a1s.subs(w3, w3crit))
assert abs(sp.N(a1c.subs(OmS, OmCrit), 40)) < 1e-35
assert sp.simplify(a1c - 81*sp.pi/288*(OmS - OmCrit)**2) == 0
print("  alpha_1 = (81 pi/288)(Omega_m - 14/27 + 2/(3 pi))^2 at the critical w_3 of the arc base")
a0, a1, a2 = (e.subs({OmS: OMV, w3: w3crit}) for e in (a0s, a1s, a2s))
assert sp.simplify(a0 - 67589*sp.pi/750000) == 0
q_star = sp.Rational(3, 2)*OMV - 1                               # deceleration of H_*
assert sp.simplify(a0 + q_star*gk/2) == 0                        # alpha_0 = -q_* gamma_k/2
A0, A1, A2 = (float(sp.N(e, 20)) for e in (a0, a1, a2))
print(f"  alpha_0 = {A0:.10f} = 67589 pi/750000, alpha_1 = {A1:.3e}, alpha_2 = {A2:.4f}")
assert abs(A0 - 0.2831161412) < 1e-10 and abs(A1 - 1.27e-8) < 0.01e-8
print(f"  alpha_2 = {A2:.4f} against 0.0937 in the optical base: the bases part at third order")
assert round(A2, 4) == -0.0951, A2

print()
print("=" * 90)
print("B. the differential form")
print("=" * 90)
L = -sp.log(1 - g/gk)
s = g*sp.exp(a*L)
Wp = 1 + 3*w3*s**2 + 5*w5*s**4
PhiV = Phi.subs(OmS, OMV)
Xi = g**2*(sp.diff(PhiV, g)/(Wp*s) - 1/g - a*sp.diff(L, g))/L
Xs = sp.expand(sp.series(Xi, g, 0, 2).removeO())
assert sp.simplify(Xs.coeff(g, 0)) == 0
X1 = sp.simplify(Xs.coeff(g, 1))
assert sp.simplify(X1 - (-2*a + 67589*sp.pi/375000)) == 0
assert sp.diff(X1, a) == -2
print("  Xi(0, alpha) = 0, dXi/dgamma'|_0 = -2 alpha + 67589 pi/375000, d^2 Xi/dgamma' dalpha = -2")

print()
print("=" * 90)
print("C. admissibility over the whole chart")
print("=" * 90)


def dlnz(gv):
    """d log(1+z)/d gamma' at k = 1."""
    return np.sqrt(max(1 - (1 - np.cos(gv))**2, 0.0))/(2*np.cos(gv) - 1)


def lnz(gv):
    return quad(dlnz, 0, gv, limit=400, epsabs=1e-14, epsrel=1e-14)[0]


def Dstar(zv):
    return quad(lambda t: 1/np.sqrt(OMF*(1 + t)**3 + 1 - OMF), 0, zv, epsabs=1e-13, epsrel=1e-13)[0]


Dstar_inf = quad(lambda t: 1/np.sqrt(OMF*(1 + t)**3 + 1 - OMF), 0, np.inf)[0]
Phin = lambda gv: Dstar(np.expm1(lnz(gv)))
print(f"  D_*(infinity) = {Dstar_inf:.4f}; Phi near the edge: "
      + ", ".join(f"{Phin(gv):.4f} at {gv}" for gv in (1.0, 1.04, 1.047)))
# z grows like 1/(gamma_k - gamma') and D_* approaches its limit like z^(-1/2)
assert round(Dstar_inf, 4) == 3.2778 and 0 < Dstar_inf - Phin(GK - 1e-9) < 0.02
print(f"  Phi(gamma_k)/gamma_k = {Dstar_inf/GK:.4f}")
assert round(Dstar_inf/GK, 2) == 3.13
# alpha > 0 iff W(gamma') < Phi(gamma').  For w_3 > 0 the polynomial W is increasing for every w_5 >= 0.
gs = np.linspace(1e-3, GK - 1e-9, 3000)
PH = np.array([Phin(gv) for gv in gs])
# the largest w_5 with W < Phi on the whole chart: min over gamma' of (Phi - gamma' - w_3 gamma'^3)/gamma'^5
ratio = (PH - gs - W3*gs**3)/gs**5
i = int(np.argmin(ratio))
res = minimize_scalar(lambda gv: (Phin(gv) - gv - W3*gv**3)/gv**5,
                      bounds=(gs[max(i - 2, 0)], min(gs[min(i + 2, len(gs) - 1)], GK - 1e-9)), method="bounded",
                      options={"xatol": 1e-10})
W5MAX, GMIN = float(res.fun), float(res.x)
print(f"  W < Phi on the whole chart iff w_5 <= {W5MAX:.4f} (binding at gamma' = {GMIN:.4f}, z = {np.expm1(lnz(GMIN)):.3f})")
assert np.all(PH - gs - W3*gs**3 > 0)                              # w_5 = 0 is admissible
assert round(W5MAX, 3) == 0.840 and round(GMIN, 3) == 0.955 and round(float(np.expm1(lnz(GMIN))), 2) == 4.05
# for w_5 above that bound the exponent is negative on an interval that opens at z = 4.05; the interval
# reaches the edge once W(gamma_k) >= D_*(infinity), i.e. w_5 >= (D_*(infinity) - gamma_k - w_3 gamma_k^3)/gamma_k^5
W5EDGE = (Dstar_inf - GK - W3*GK**3)/GK**5
print(f"  the negative interval reaches the edge for w_5 >= {W5EDGE:.4f}")
assert round(W5EDGE, 3) == 1.719
fz1 = lambda gv: Phin(gv) - (gv + W3*gv**3 + 1.0*gv**5)
up = brentq(fz1, 1.0, GK - 1e-9, xtol=1e-12)
print(f"    w_5 = 1.0: alpha < 0 for {brentq(fz1, 0.6, 0.95, xtol=1e-12):.4f} < gamma' < {up:.4f}, z up to {np.expm1(lnz(up)):.1f}")
assert fz1(0.9) < 0 and fz1(up + 1e-6) > 0
rows = []
for w5v in (1.0, 2.0, 5.0):
    fz = lambda gv: Phin(gv) - (gv + W3*gv**3 + w5v*gv**5)
    gg = np.linspace(0.3, GK - 1e-9, 600)
    vv = [fz(gv) for gv in gg]
    j0 = next(j for j in range(len(gg) - 1) if vv[j] > 0 >= vv[j + 1])
    gc = brentq(fz, gg[j0], gg[j0 + 1], xtol=1e-12)
    rows.append((w5v, gc, np.expm1(lnz(gc))))
    print(f"    w_5 = {w5v:.1f}: alpha changes sign at gamma' = {gc:.4f}, z = {np.expm1(lnz(gc)):.3f}")
assert all(rows[j][1] > rows[j + 1][1] for j in range(len(rows) - 1))
# the artanh envelope of the double root: W(u) = u_star artanh(u/u_star), whose range is the real line
alpha_art = lambda gv: np.log(USTAR*np.tanh(Phin(gv)/USTAR)/gv)/(-np.log(1 - gv/GK))
AA = np.array([alpha_art(gv) for gv in gs])
s_edge = USTAR*np.tanh(Dstar_inf/USTAR)
print(f"  artanh envelope: alpha > 0 on the whole chart (min {AA.min():.4f}),"
      f" alpha -> 0 at the edge ({alpha_art(GK - 1e-9):.4f} at gamma_k - 1e-9),"
      f" gamma' Delta^alpha -> {s_edge:.4f} < u_star = {USTAR:.4f}")
assert round(1/(5*USTAR**4), 4) == 0.0059 and 1/(5*USTAR**4) < W5MAX   # quintic coefficient of the artanh
assert AA.min() > 0 and alpha_art(GK - 1e-9) < 0.04 and s_edge < USTAR and round(s_edge, 3) == 2.116
for gv in (0.02, 0.04):                                               # the series against the exact exponent
    rem = alpha_art(gv) - (A0 + A1*gv + A2*gv**2)
    print(f"  gamma' = {gv}: exact alpha - series through gamma'^2 = {rem:.2e}")
    assert abs(rem) < 2*gv**3

print()
print("=" * 90)
print("D. uniqueness: the solutions of the differential form")
print("=" * 90)
# H_app = H_* at every redshift is d D_app/dz = d D_*/dz, so its solutions are W(gamma' Delta^alpha) = Phi + C.
# For each C and gamma' this has one solution, alpha_C = ln(W^{-1}(Phi + C)/gamma')/L, because W is
# increasing and L > 0.  A bounded alpha gives gamma' Delta^alpha -> 0 at the observer, hence C = 0.
alpha_C = lambda gv, C: np.log(USTAR*np.tanh((Phin(gv) + C)/USTAR)/gv)/(-np.log(1 - gv/GK))
# the differential form holds for every C: D_app(alpha_C) - D_* is constant, checked by finite differences
for C in (1e-3, 0.1):
    g1, g2 = 0.3, 0.6
    Dapp = lambda gv: USTAR*np.arctanh(gv*(1 - gv/GK)**(-alpha_C(gv, C))/USTAR)
    assert abs((Dapp(g2) - Phin(g2)) - (Dapp(g1) - Phin(g1))) < 1e-10 and abs(Dapp(g1) - Phin(g1) - C) < 1e-10
# C > 0: alpha_C is unbounded at the observer, like C gamma_k/gamma'^2, the linearised rigidity of part B
C = 1e-6
lin = [(alpha_C(gv, C) - alpha_C(gv, 0.0))*gv**2/(C*GK) for gv in (0.02, 0.01, 0.005)]
print("  (alpha_C - alpha_0) gamma'^2/(C gamma_k) at gamma' = 0.02, 0.01, 0.005, C = 1e-6: "
      + ", ".join(f"{v:.4f}" for v in lin))
assert all(abs(v - 1) < 0.05 for v in lin) and abs(lin[-1] - 1) < abs(lin[0] - 1)
big = [alpha_C(gv, 1e-3) for gv in (1e-2, 1e-3, 1e-4)]
print("  alpha_C with C = 1e-3 at gamma' = 1e-2, 1e-3, 1e-4: " + ", ".join(f"{v:.1f}" for v in big))
assert big[0] < big[1] < big[2] and big[2] > 50
# C < 0: Phi + C < 0 near the observer, where no gamma' Delta^alpha > 0 solves the equation
assert Phin(1e-3) - 1e-2 < 0
print("  C < 0 has no solution near the observer; C = 0 is the only solution bounded there,")
print("  and it is analytic at the observer: ln(W^{-1}(Phi)/gamma') and L are analytic with a common simple zero")
print("\nALL CHECKS PASSED.")
