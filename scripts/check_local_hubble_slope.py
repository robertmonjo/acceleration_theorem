"""Section sec:localH0: what a local Hubble constant above 1/tau0 requires.

(a) A first-order coefficient lambda of the identification, F(d) = lambda d + c1 d^2 + c2 d^3, gives
    D_app = lambda z + ..., so H0 = 1/(lambda tau0), q_app = q_base - 2 c1/lambda, and in the flat continuation of
    Proposition prop:extension A(1) = lambda; H0 t_A0 = <A>/A(1) does not depend on lambda.
(b) The attributed radiation of Eq. eq:densities is (j_app - 1)/2, so the contact of Proposition prop:tangency fixes
    j_app = 1, the flat comparator without radiation.
(c) The comparator lapse A = (1+z)/E is not monotone (maximum 1.15 at z = 0.65, A -> 0); H0 t_A0 = T(0) = 0.958493.
(d) H0 t_A0 = 1 needs a completion beyond the matched order: E = E_* exp[-b (z/(1+z))^n].
    n = 2 changes j_app (attributed radiation < 0, excluded by the contact); n = 3 keeps q_app and j_app,
    b = 0.224321, and with lambda = T(0) (clock age 0.9585 tau0, local value 1/t_A0) the comoving distance to
    z* (Planck 2018) grows by 7.1 per cent and H there falls by 17 per cent at fixed tau0.
(e) The SH0ES reading of the local slope (q0 = -0.55 and the window 0.0233 < z < 0.15 of Riess et al. 2022, j0 = 1)
    applied to the comparator returns H0 = 1/tau0 to 4e-4; j0 = 0 or 2 moves it by less than 0.2 per cent.
Units tau0 = 1, c = 1.
(f) The factor 1/T(0) = 1.043 is about half of the ratio 1.084 of the ladder and microwave-background values of
    the Introduction (h = 0.7304 and 0.6736).
"""
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq
from constants import H0_LADDER, H0_PLANCK, OM_APP, Q0_LADDER, Q_APP, Z_HF_LADDER, Z_STAR_PLANCK

# (a) first-order coefficient lambda
z, lam, a2, a3, c1, c2, qb = sp.symbols("z lambda a2 a3 c1 c2 q_b", real=True)
d = z + a2 * z**2 + a3 * z**3                      # base distance, q_base = 1 - 2 a2
u = sp.expand(lam * d + c1 * d**2 + c2 * d**3)
D1 = sp.diff(u, z).subs(z, 0)
D2 = sp.diff(u, z, 2).subs(z, 0) / 2
assert sp.simplify(D1 - lam) == 0                  # H0 = 1/(lambda tau0)
q = sp.simplify(1 - 2 * D2 / D1)                   # D = (z + (1-q)/2 z^2)/H0
assert sp.simplify(q - ((1 - 2 * a2) - 2 * c1 / lam)) == 0
A1 = sp.diff(u, z).subs(z, 0) * (1 + 0)            # A = (1+z) dD_app/dz on the flat member
assert sp.simplify(A1 - lam) == 0
print("(a) H0 = 1/(lambda tau0), q_app = q_base - 2 c1/lambda, A(1) = lambda")

# (b) attributed radiation from the jet
j_app = 2 - 2 * c1 + 12 * c1**2 - 6 * c2
Om_r = 6 * c1**2 - c1 + sp.Rational(1, 2) - 3 * c2
assert sp.simplify(Om_r - (j_app - 1) / 2) == 0
print("(b) Omega_r^attr = (j_app - 1)/2")

# (c) comparator lapse
OM = OM_APP
assert abs(OM - 0.306312) < 1e-6
Es = lambda x: np.sqrt(1 + OM * ((1 + x) ** 3 - 1))
T0 = quad(lambda x: 1 / ((1 + x) * Es(x)), 0, np.inf, limit=500)[0]
OL = 1 - OM
assert abs(T0 - 2 / (3 * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / OM))) < 1e-9
assert abs(T0 - 0.958493) < 5e-7
A = lambda x: (1 + x) / Es(x)
zz = np.linspace(0, 3, 300001)
imax = int(np.argmax(A(zz)))
assert abs(A(zz[imax]) - 1.147) < 1e-3 and abs(zz[imax] - 0.65) < 0.01   # maximum 1.15 at z ~ 0.65
assert A(1e4) < 0.02
print(f"(c) T(0) = {T0:.6f}; A peaks at {A(zz[imax]):.4f}, z = {zz[imax]:.3f}; A -> 0")


def jerk(n, b):
    zz, bb = sp.symbols("zz bb")
    E = sp.sqrt(1 + OM * ((1 + zz) ** 3 - 1)) * sp.exp(-bb * (zz / (1 + zz)) ** n)
    qq = (1 + zz) * sp.diff(E, zz) / E - 1
    jj = qq * (2 * qq + 1) + (1 + zz) * sp.diff(qq, zz)
    return float(qq.subs({zz: 0, bb: b})), float(jj.subs({zz: 0, bb: b}))


DM0 = quad(lambda x: 1 / Es(x), 0, Z_STAR_PLANCK, limit=500)[0]
res = {}
for n in (2, 3):
    Eb = lambda x, b, n=n: Es(x) * np.exp(-b * (x / (1 + x)) ** n)
    b = brentq(lambda b: quad(lambda x: 1 / ((1 + x) * Eb(x, b)), 0, np.inf, limit=500)[0] - 1, 0, 2, xtol=1e-12)
    q0, j0 = jerk(n, b)
    DMb = quad(lambda x: 1 / Eb(x, b), 0, Z_STAR_PLANCK, limit=500)[0]
    ratio = T0 * DMb / DM0                          # lambda = T(0): same tau0 and same clock age
    res[n] = (b, q0, j0, ratio)
    print(f"(d) n = {n}: b = {b:.6f}, q_app = {q0:.6f}, j_app = {j0:.6f}, Omega_r^attr = {(j0 - 1) / 2:+.4f}, "
          f"D_M(z*) ratio at fixed tau0 = {ratio:.4f}")
assert abs(res[2][1] - Q_APP) < 1e-6 and abs(res[2][2] - 0.689303) < 1e-6 and (res[2][2] - 1) / 2 < 0
assert abs(res[3][0] - 0.224321) < 1e-6
assert abs(res[3][1] - Q_APP) < 1e-6 and abs(res[3][2] - 1) < 1e-9
assert abs(res[3][3] - 1.0710) < 5e-4
H_rec = np.exp(-res[3][0] * (Z_STAR_PLANCK / (1 + Z_STAR_PLANCK)) ** 3) / T0     # H_b/H_* at z*, same tau0, lambda = T(0)
print(f"(d) n = 3: H at z* relative to the comparator at fixed tau0 = {H_rec:.4f}")
assert abs(H_rec - 0.834) < 1e-3
assert abs(1 / T0 - 1.0433) < 5e-4                  # local value raised by 4.3 per cent at lambda = T(0)
# (e) the slope of the local Hubble diagram as SH0ES reads it: the cosmographic luminosity distance with
#     q0 = -0.55 (Riess et al. 2022, Sect. 5) and the LCDM jerk j0 = 1, fitted over the Hubble-flow window
#     0.0233 < z < 0.15 (Riess et al. 2022, Sect. 6.7), to the luminosity distance of the comparator H0 E(z).
#     Least squares in magnitudes on a uniform grid; H0_fit/H0 is the factor by which the inferred value departs.
def dl_cosmo(x, q0, j0):
    return x * (1 + 0.5 * (1 - q0) * x - (1 - q0 - 3 * q0 ** 2 + j0) * x ** 2 / 6)


zw = np.linspace(*Z_HF_LADDER, 400)
dl_true = np.array([(1 + x) * quad(lambda y: 1 / Es(y), 0, x)[0] for x in zw])
slope = {}
for j0 in (0.0, 1.0, 2.0):
    slope[j0] = float(np.exp(np.mean(np.log(dl_cosmo(zw, Q0_LADDER, j0) / dl_true))))
    print(f"(e) q0 = {Q0_LADDER}, j0 = {j0:.0f}: H0_fit/H0 = {slope[j0]:.5f}")
assert abs(slope[1.0] - 1) < 5e-4                   # 1/tau0 to 4e-4 with the SH0ES law
assert max(abs(v - 1) for v in slope.values()) < 3e-3   # j0 matters below 0.3 per cent in this window
# (f) the factor 1/T(0) against the ratio of the ladder and microwave-background values quoted in the
# Introduction, Riess et al. 2022 and Planck 2018: the factor is about half of the gap
ratio = H0_LADDER / H0_PLANCK
share = (1 / T0 - 1) / (ratio - 1)
print(f"(f) 1/T(0) = {1 / T0:.4f} against the ratio {ratio:.4f}: {100 * share:.0f} per cent of the gap")
assert abs(1 / T0 - 1.043) < 5e-4 and abs(ratio - 1.084) < 5e-4 and 0.45 < share < 0.55
print("check_local_hubble_slope: OK")
