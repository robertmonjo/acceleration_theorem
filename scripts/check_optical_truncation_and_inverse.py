"""Truncation bias and the exact inverse problem, with the optical base D_M, at k = 1.

The arc base is the main one of the manuscripts (check_arc_base.py, check_arc_inverse.py); this script
checks the optical base, which they give as the alternative.

The critical identification is the power class Delta = (1 - gamma'/gamma_k)^(-alpha) at the double
root, alpha = pi/27 + 1/6 (c_1 = 1/9 + 1/(2 pi)), carrying the arctan envelope
W(u) = u_0 arctan(u/u_0) with u_0 = 6 pi sqrt(2)/sqrt(40 pi^2 + 36 pi + 81), whose cubic coefficient
w_3 = -1/(3 u_0^2) = -0.276232 is the one the double root requires with D_M as base.  The inferred
distance is D_app = D_M F(d)/d, D_M = sin(gamma')/sqrt(g00), d = gamma', F(d) = W(gamma' Delta^alpha).

A. Control: the same uniform fit, applied to the arc-base identification D = W(gamma' Delta^alpha)
   with the artanh envelope u_star = 2.416113322, reproduces q = -0.5156, j = 0.6049, s = -0.0667.
B. The local jet of the critical identification (q_app = -0.540532, j_app = 1) and the fit of the
   truncated comoving-distance series through the snap over 0 < z < 1 (80 uniform nodes, no noise,
   no weights); separations of c_1, q and j from the hierarchy with s_0 free of Luongo and Muccino 2024
   (constants.py), with the error on the side of the model value; the snap is fitted but not compared.
   The fitted jerks of the arc base and of flat LCDM over 0 < z < z_max, up to the largest redshift of
   the data, z = 2.33: the order of the two separations changes with the range.
C. The exact inverse problem against a flat LCDM H_* with Omega_m = 0.306192: the series of the
   position-dependent exponent alpha(gamma'), the derivatives of the right-hand side Xi of
   gamma'^2 alpha' = Xi(gamma', alpha), and the sign of alpha near the apparent boundary.
"""
import warnings
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq, curve_fit
from scipy.integrate import IntegrationWarning
from constants import COSMOGRAPHY_LM2024, OM_APP, OM_PLANCK, OM_PRD2018, Q_APP, Z_MAX_LM2024
warnings.simplefilter('ignore', IntegrationWarning)

GK = np.pi/3
ALPHA = np.pi/27 + 1/6
U0 = 6*np.pi*np.sqrt(2)/np.sqrt(40*np.pi**2 + 36*np.pi + 81)
W3 = -1/(3*U0**2)
USTAR = 6*np.pi*np.sqrt(2)/np.sqrt(32*np.pi**2 - 36*np.pi - 81)
assert abs(ALPHA - 0.283021950) < 1e-9 and abs(U0 - 1.0985053) < 1e-7 and abs(W3 + 0.2762322767) < 1e-9


def dlnz(g):
    """d log(1+z)/d gamma' at k = 1: sqrt(1-(1-cos g)^2)/g00, Eq. lnzangle differentiated."""
    return np.sqrt(max(1 - (1 - np.cos(g))**2, 0.0))/(2*np.cos(g) - 1)


def lnz(g):
    return quad(dlnz, 0, g, limit=400, epsabs=1e-14, epsrel=1e-14)[0]


def g_of_z(z):
    return brentq(lambda g: np.expm1(lnz(g)) - z, 1e-14, GK - 1e-9, xtol=1e-15)


def D_opt(z):
    g = g_of_z(z)
    s = g*(1 - g/GK)**(-ALPHA)
    DM = np.sin(g)/np.sqrt(2*np.cos(g) - 1)
    return DM*U0*np.arctan(s/U0)/g


def D_arc(z):
    g = g_of_z(z)
    s = g*(1 - g/GK)**(-ALPHA)
    return USTAR*np.arctanh(s/USTAR)


def ser_s(z, q0, j0, s0):
    """Comoving distance of a flat comparator through z^4 (Eq. refexp)."""
    c3 = -(j0 - 3*q0**2 - 4*q0 - 2)/6
    c4 = (10*j0*q0 + 9*j0 - 15*q0**3 - 27*q0**2 - 18*q0 + s0 - 6)/24
    return z - (1 + q0)*z**2/2 + c3*z**3 + c4*z**4


ZS = np.linspace(0.02, 1.0, 80)


def fit(D):
    pars, _ = curve_fit(ser_s, ZS, np.array([D(z) for z in ZS]), p0=[-0.5, 1.0, -0.5], maxfev=60000)
    return pars


print("=" * 90)
print("A. control: the arc-base fit")
print("=" * 90)
pa = fit(D_arc)
print(f"  arc base, artanh u_star: q = {pa[0]:.4f}, j = {pa[1]:.4f}, s = {pa[2]:.4f}")
assert np.allclose(pa, [-0.5156, 0.6049, -0.0667], atol=6e-5)

print()
print("=" * 90)
print("B. the optical base")
print("=" * 90)
# local jet from a polynomial fit of D_app at very small z
zl = np.linspace(1e-4, 2e-2, 60)
co = np.polyfit(zl, [D_opt(z) for z in zl], 5)[::-1]
q_loc = -2*co[2] - 1
j_loc = 12*co[2]**2 + 4*co[2] - 6*co[3] + 1
print(f"  local: q_app = {q_loc:.6f}, j_app = {j_loc:.4f}")
assert abs(q_loc + 0.540532) < 2e-5 and abs(j_loc - 1) < 2e-3
po = fit(D_opt)
qf, jf, sf = po
c1f = -qf/2
print(f"  fitted over 0<z<1: c_1 = {c1f:.4f}, q = {qf:.4f}, j = {jf:.4f}, s = {sf:.4f}")
OBS = COSMOGRAPHY_LM2024
OBS_C1 = (-OBS["q"][0]/2, OBS["q"][2]/2, OBS["q"][1]/2)     # c_1 = -q_0/2


def nsig(model, obs):
    """(model - observed)/sigma, with the error on the side of the model value."""
    v, up, lo = obs
    return (model - v)/(up if model > v else lo)


ns = {"c1": nsig(c1f, OBS_C1), "q": nsig(qf, OBS["q"]), "j": nsig(jf, OBS["j"])}
print("  separations / sigma:", {k_: round(v, 2) for k_, v in ns.items()})
lim_q = nsig(Q_APP, OBS["q"])
lim_j = nsig(1, OBS["j"])
print(f"  limits compared directly: q {lim_q:.2f} sigma, j {lim_j:.2f} sigma;"
      f" truncation shift of j = {1 - jf:.4f} = {(1 - jf)/OBS['j'][1]:.2f} sigma;"
      f" ratio of the two j separations = {lim_j/abs(ns['j']):.1f}")
assert abs(ns["c1"] + ns["q"]) < 1e-12
EXPECTED = (-0.5180, 0.8257, -0.3290)
assert np.allclose(po, EXPECTED, atol=6e-5), po
assert [round(float(ns[k_]), 2) for k_ in ('c1', 'q', 'j')] == [0.22, -0.22, 1.83]
# the same truncated fit applied to flat LCDM: the jerk separation is shared by the standard model
from scipy.integrate import quad as _quad
for Om, jexp, nexp in ((round(OM_PLANCK, 3), 0.848, 1.98), (OM_APP, 0.856, 2.05)):
    D_l = lambda z, Om=Om: _quad(lambda x: 1/np.sqrt(Om*(1 + x)**3 + 1 - Om), 0, z)[0]
    ql, jl, sl = fit(D_l)
    nl = nsig(jl, OBS["j"])
    print(f"  flat LCDM, Omega_m = {Om:.4f}: fitted j = {jl:.4f}, {nl:.2f} sigma")
    assert round(float(jl), 3) == jexp and round(float(nl), 2) == nexp
    assert nl > ns["j"]
    if Om == round(OM_PLANCK, 3):
        nql = nsig(ql, OBS["q"])
        print(f"    and q = {ql:.4f} ({nql:.2f} sigma)")
        assert round(float(nql), 2) == -0.20
# the arc reading of the base, against the same measurements
na = {"c1": nsig(-pa[0]/2, OBS_C1), "q": nsig(pa[0], OBS["q"]), "j": nsig(pa[1], OBS["j"])}
print("  arc reading, separations / sigma:", {k_: round(v, 2) for k_, v in na.items()})
assert [round(float(na[k_]), 2) for k_ in ('c1', 'q', 'j')] == [0.20, -0.20, 0.25]
assert round(float(-pa[0]/2), 4) == 0.2578
# in the arc base the truncation moves the jerk by 0.40 (2.8 sigma), and comparing the limit directly
# overstates the jerk separation by a factor of about 12
sh_a = 1 - pa[1]
print(f"  arc base: truncation shift of j = {sh_a:.4f} = {sh_a/OBS['j'][1]:.2f} sigma; ratio = {lim_j/na['j']:.1f}")
assert round(float(sh_a), 2) == 0.40 and round(float(sh_a/OBS['j'][1]), 1) == 2.8 and round(float(lim_j/na['j'])) == 12
# the range of the fit: arc base and flat LCDM (Omega_m of Planck) over 0 < z < z_max
OM_PL = round(OM_PLANCK, 3)
D_pl = lambda z: _quad(lambda x: 1/np.sqrt(OM_PL*(1 + x)**3 + 1 - OM_PL), 0, z)[0]
rng = {}
for zmax in (0.5, 1.0, 1.5, 2.0, Z_MAX_LM2024):
    zs_ = np.linspace(0.02, zmax, 80)
    ja = curve_fit(ser_s, zs_, np.array([D_arc(z) for z in zs_]), p0=[-0.5, 1.0, -0.5], maxfev=60000)[0][1]
    jl = curve_fit(ser_s, zs_, np.array([D_pl(z) for z in zs_]), p0=[-0.5, 1.0, -0.5], maxfev=60000)[0][1]
    rng[zmax] = (ja, nsig(ja, OBS["j"]), jl, nsig(jl, OBS["j"]))
    print(f"  0 < z < {zmax:4.2f}: fitted j arc {ja:.3f} ({rng[zmax][1]:+.2f} sigma), "
          f"LCDM {jl:.3f} ({rng[zmax][3]:+.2f} sigma)")
assert abs(rng[1.0][1]) < abs(rng[1.0][3])                          # over 0 < z < 1 the arc base is closer
ja, na_, jl, nl_ = rng[Z_MAX_LM2024]
assert abs(na_) > abs(nl_)                                          # up to the data's z_max, LCDM is closer
assert [round(float(ja), 3), round(float(na_), 2), round(float(jl), 3), round(float(nl_), 2)] == [0.390, -2.58, 0.603, 0.23]
assert round(lim_q, 2) == -0.51 and round(lim_j, 2) == 3.07 and round(1 - jf, 2) == 0.17

print()
print("=" * 90)
print("C. the exact inverse problem")
print("=" * 90)
g, x, zz = sp.symbols("gamma x z")
OmS = sp.Symbol("Omega_m")
Om = OmS
OMV = sp.Rational(str(OM_PRD2018))
N = 6
gk = sp.pi/3
h = 1/(sp.sin(x) + sp.sqrt(1 - (1 - sp.cos(x))**2))
g00 = 2*sp.cos(g) - 1
lnz_s = sp.series(sp.integrate(sp.series(h, x, 0, N + 1).removeO(), (x, 0, g)) - sp.log(g00)/2, g, 0, N + 1).removeO()
zg = sp.series(sp.exp(lnz_s) - 1, g, 0, N).removeO()
Dsz = sp.integrate(sp.series(1/sp.sqrt(Om*(1 + x)**3 + 1 - Om), x, 0, N).removeO(), (x, 0, zz))
Dsg = sp.expand(sp.series(Dsz.subs(zz, zg), g, 0, N).removeO())
DMg = sp.series(sp.sin(g)/sp.sqrt(g00), g, 0, N + 1).removeO()
w3, w5, a = sp.symbols("w_3 w_5 alpha")
Phi = sp.expand(sp.series(g*Dsg/DMg, g, 0, N).removeO())       # W(s) = Phi(gamma')
s_of = sp.expand(sp.series(Phi - w3*Phi**3 + (3*w3**2 - w5)*Phi**5, g, 0, N).removeO())
num = sp.series(sp.log(s_of/g), g, 0, N - 1).removeO()
den = sp.series(sp.log(1 - g/gk), g, 0, N).removeO()
aser = sp.expand(sp.series(-num/den, g, 0, 3).removeO())
a0s, a1s, a2s = (sp.simplify(aser.coeff(g, i)) for i in range(3))
assert w5 not in a2s.free_symbols
# alpha_1 vanishes when the prescribed Omega_m is the critical one and w_3 is critical
w3crit = -(40*sp.pi**2 + 36*sp.pi + 81)/(216*sp.pi**2)
OmCrit = sp.Rational(14, 27) - 2/(3*sp.pi)
assert abs(sp.N(a1s.subs({w3: w3crit, OmS: OmCrit}), 40)) < 1e-35
assert sp.simplify(sp.expand(a1s.subs(w3, w3crit) - 81*sp.pi/288*(OmS - OmCrit)**2)) == 0
print("  alpha_1 = (81 pi/288)(Omega_m - 14/27 + 2/(3 pi))^2 at critical w_3")
a0, a1, a2 = (e.subs(OmS, OMV) for e in (a0s, a1s, a2s))
w3c = sp.Float(W3, 30)
assert sp.simplify(a0 - 67589*sp.pi/750000) == 0
q_star = sp.Rational(3, 2)*OMV - 1                               # deceleration of H_*
assert sp.simplify(a0 + q_star*gk/2) == 0                        # alpha_0 = -q_* gamma_k/2
A0, A1, A2 = (float(sp.N(e.subs(w3, w3c), 20)) for e in (a0, a1, a2))
print(f"  alpha_0 = {A0:.10f} = 67589 pi/750000, alpha_1 = {A1:.3e}, alpha_2 = {A2:.4f}  (w_3 critical)")
assert abs(A0 - 0.2831161412) < 1e-10 and abs(A1 - 1.27e-8) < 0.01e-8 and abs(A2 - 0.0937) < 5e-5
# alpha_1 vanishes exactly when Omega_m is the critical value 14/27 - 2/(3 pi)
# Xi(gamma', alpha) := gamma'^2 alpha' from d/dgamma [W(s)] = Phi', s = gamma e^{alpha L}
L = -sp.log(1 - g/gk)
s = g*sp.exp(a*L)
Wp = 1 + 3*w3*s**2 + 5*w5*s**4
Phi = Phi.subs(OmS, OMV)
Xi = g**2*(sp.diff(Phi, g)/(Wp*s) - 1/g - a*sp.diff(L, g))/L
Xs = sp.expand(sp.series(Xi, g, 0, 2).removeO())
assert sp.simplify(Xs.coeff(g, 0)) == 0
X1 = sp.simplify(Xs.coeff(g, 1))
assert sp.simplify(X1 - (-2*a + 67589*sp.pi/375000)) == 0
assert sp.diff(X1, a) == -2
print("  Xi(0, alpha) = 0, dXi/dgamma'|_0 = -2 alpha + 67589 pi/375000, d^2 Xi/dgamma' dalpha = -2")

# sign of alpha near the boundary: Phi -> 0 at gamma_k because D_M diverges and D_* stays finite
OMF = OM_PRD2018
Dstar = lambda z: quad(lambda t: 1/np.sqrt(OMF*(1 + t)**3 + 1 - OMF), 0, z, epsabs=1e-13, epsrel=1e-13)[0]
Dstar_inf = quad(lambda t: 1/np.sqrt(OMF*(1 + t)**3 + 1 - OMF), 0, np.inf)[0]
Phin = lambda gv: gv*Dstar(np.expm1(lnz(gv)))/(np.sin(gv)/np.sqrt(2*np.cos(gv) - 1))
print(f"  D_*(infinity) = {Dstar_inf:.4f}; Phi near the edge: "
      + ", ".join(f"{Phin(gv):.4f} at {gv}" for gv in (1.0, 1.04, 1.047)))
assert Phin(1.047) < 0.1
# with an increasing envelope, alpha > 0 iff W(gamma') < Phi(gamma'); find where that fails
W5MIN = 9*W3**2/20                                                # least w_5 with W increasing
print(f"  least w_5 for which u + w_3 u^3 + w_5 u^5 is increasing: 9 w_3^2/20 = {W5MIN:.6f}")
rows = []
for w5v in (W5MIN, 0.1, 0.5, 0.869, 2.0):
    fz = lambda gv: Phin(gv) - (gv + W3*gv**3 + w5v*gv**5)
    gs = np.linspace(0.05, GK - 1e-4, 400)
    v = [fz(gv) for gv in gs]
    i = next(i for i in range(len(gs) - 1) if v[i] > 0 >= v[i + 1])
    gc = brentq(fz, gs[i], gs[i + 1], xtol=1e-12)
    rows.append((w5v, gc, np.expm1(lnz(gc))))
    print(f"    w_5 = {w5v:.6f}: alpha changes sign at gamma' = {gc:.4f}, z = {np.expm1(lnz(gc)):.3f}")
assert all(rows[i][1] > rows[i + 1][1] for i in range(len(rows) - 1))
assert abs(rows[0][1] - 0.9679) < 1e-4 and abs(rows[0][2] - 4.477) < 2e-3
# the arctan envelope of the critical identification itself
fz = lambda gv: Phin(gv) - U0*np.arctan(gv/U0)
gc = brentq(fz, 0.5, GK - 1e-4, xtol=1e-12)
print(f"    arctan envelope u_0 = {U0:.7f}: alpha changes sign at gamma' = {gc:.4f}, z = {np.expm1(lnz(gc)):.3f}")
print("\nALL CHECKS PASSED.")
