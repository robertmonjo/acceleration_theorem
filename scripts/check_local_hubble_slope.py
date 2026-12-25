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
    z = 1090 grows by 7.1 per cent and H there falls by 17 per cent at fixed tau0.
Units tau0 = 1, c = 1.
"""
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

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
Q_APP = -0.540532
OM = 2 * (1 + Q_APP) / 3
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


DM0 = quad(lambda x: 1 / Es(x), 0, 1090, limit=500)[0]
res = {}
for n in (2, 3):
    Eb = lambda x, b, n=n: Es(x) * np.exp(-b * (x / (1 + x)) ** n)
    b = brentq(lambda b: quad(lambda x: 1 / ((1 + x) * Eb(x, b)), 0, np.inf, limit=500)[0] - 1, 0, 2, xtol=1e-12)
    q0, j0 = jerk(n, b)
    DMb = quad(lambda x: 1 / Eb(x, b), 0, 1090, limit=500)[0]
    ratio = T0 * DMb / DM0                          # lambda = T(0): same tau0 and same clock age
    res[n] = (b, q0, j0, ratio)
    print(f"(d) n = {n}: b = {b:.6f}, q_app = {q0:.6f}, j_app = {j0:.6f}, Omega_r^attr = {(j0 - 1) / 2:+.4f}, "
          f"D_M(1090) ratio at fixed tau0 = {ratio:.4f}")
assert abs(res[2][1] - Q_APP) < 1e-6 and abs(res[2][2] - 0.689303) < 1e-6 and (res[2][2] - 1) / 2 < 0
assert abs(res[3][0] - 0.224321) < 1e-6
assert abs(res[3][1] - Q_APP) < 1e-6 and abs(res[3][2] - 1) < 1e-9
assert abs(res[3][3] - 1.0710) < 5e-4
H_rec = np.exp(-res[3][0] * (1090 / 1091) ** 3) / T0     # H_b/H_* at z = 1090, same tau0, lambda = T(0)
print(f"(d) n = 3: H at z = 1090 relative to the comparator at fixed tau0 = {H_rec:.4f}")
assert abs(H_rec - 0.834) < 1e-3
assert abs(1 / T0 - 1.0433) < 5e-4                  # local value raised by 4.3 per cent at lambda = T(0)
print("check_local_hubble_slope: OK")
