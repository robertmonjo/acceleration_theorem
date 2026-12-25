"""Chronometers that read the apparent history need a lapse A(tau), which replaces the spatial projection.

Metric A(tau)^2 dtau^2 - tau^2 (dchi^2 + F_s(chi)^2 dOmega^2), observer at tau0 = 1, comoving sources at fixed chi.
With A(tau) = (1+z)/(tau0 H_app(z)), z = tau0/tau - 1, the comoving proper time t_c = int A dtau is the integrated
apparent time. Checked by integrating the radial null geodesic equations (no conserved quantity used):
  1. the measured redshift is 1 + z = tau0/tau_e for this A as well (a = tau in the time t_c);
  2. the differential age of comoving sources, H := -(1+z)^-1 dz/ds_e, equals H_app(z): chronometers read the
     apparent history;
  3. the radial coordinate gives tau0 chi(z) = D_app(z) = int dz/H_app: the SN distance is reproduced only if
     F_s = identity, so no spatial projection is left;
  4. the clock age today is F_t tau0;
  5. A depends on tau, so xi = tau d_tau is not homothetic (L_xi g = 2g needs dA/dtau = 0); the departure is
     exactly the apparent deceleration, d ln A/d ln tau = q_app(z), so the lapse is homothetic only for coasting;
  6. keeping the spatial projection P of the theorem (which maps the g distance tau0 ln(1+z) of A = 1 onto D_app)
     on top of this lapse applies the apparent history twice: P(D_app(z)) != D_app(z).
H_app is the flat LCDM that osculates the theorem, Omega_m = 2(1 + q_app)/3, q_app = -0.540532 (as in
check_clock_viewpoints.py); the check does not depend on that choice beyond the numbers printed.
"""
import numpy as np
from scipy.integrate import quad, solve_ivp

TAU0, Q_APP = 1.0, -0.540532
OM = 2 * (1 + Q_APP) / 3
OL = 1 - OM
F_T = 2 / (3 * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / OM))


def E(z):
    return np.sqrt(OM * (1 + z) ** 3 + OL)


def H_app(z):
    return E(z) / TAU0


def A(tau):
    z = TAU0 / tau - 1
    return (1 + z) / (TAU0 * H_app(z))


def dA_dtau(tau):
    z = TAU0 / tau - 1
    dE = 1.5 * OM * (1 + z) ** 2 / E(z)
    dA_dz = (E(z) - (1 + z) * dE) / E(z) ** 2
    return dA_dz * (-TAU0 / tau ** 2)


def D_app(z):
    return quad(lambda x: 1 / H_app(x), 0, z, epsabs=1e-13, epsrel=1e-12)[0]


def geodesic(z_max=2.5, n=3000):
    """Past radial null geodesic of A(tau)^2 dtau^2 - tau^2 dchi^2 from (tau0, 0); L = (A^2 taud^2 - tau^2 chid^2)/2."""
    def rhs(l, y):
        tau, chi, P, Q = y                      # P = A^2 taud, Q = tau^2 chid
        a = A(tau)
        taud, chid = P / a ** 2, Q / tau ** 2
        return [taud, chid, a * dA_dtau(tau) * taud ** 2 - tau * chid ** 2, 0.0]
    a0 = A(TAU0)
    y0 = [TAU0, 0.0, a0 ** 2 * (-1 / a0), TAU0 ** 2 * (1 / TAU0)]
    stop = lambda l, y: y[0] - TAU0 / (1 + z_max)
    stop.terminal = True
    sol = solve_ivp(rhs, (0, 50), y0, events=stop, rtol=1e-12, atol=1e-14, dense_output=True, max_step=0.005)
    lam = np.linspace(0, sol.t[-1], n)
    tau, chi, P, _ = sol.sol(lam)
    omega = np.array([A(t) for t in tau]) * (P / np.array([A(t) for t in tau]) ** 2)   # g(U, p), U = d_tau/A
    return tau, chi, omega / omega[0]


def proper_age(tau):
    return quad(A, 0, tau, epsabs=1e-13, epsrel=1e-12, limit=200)[0]


tau, chi, opz = geodesic()
z = opz - 1
dev_z = np.max(np.abs(opz * tau / TAU0 - 1))
sel = slice(10, -10)
s_e = np.array([proper_age(t) for t in tau])
H_clk = -np.gradient(opz, s_e) / opz
dev_H = np.max(np.abs(H_clk[sel] / H_app(z[sel]) - 1))
dev_D = max(abs(TAU0 * c / D_app(zz) - 1) for c, zz in zip(chi[50::300], z[50::300]))
age = proper_age(TAU0)
zz = np.linspace(0, 3, 301)
taus = TAU0 / (1 + zz)
homot = np.max(np.abs(taus * np.array([dA_dtau(t) for t in taus]) / np.array([A(t) for t in taus])))

print(f"Omega_m {OM:.4f}, F_t {F_T:.4f}")
print(f"1. max |(1+z) tau_e/tau0 - 1| along the geodesic: {dev_z:.2e}")
print(f"2. max |H_clock/H_app - 1| for 0 < z < {z[-1]:.2f}: {dev_H:.2e}")
print(f"3. max |tau0 chi/D_app - 1|: {dev_D:.2e}")
print(f"4. clock age today {age:.5f} tau0 (F_t = {F_T:.5f})")
q_of_z = (1 + zz) * 1.5 * OM * (1 + zz) ** 2 / E(zz) ** 2 - 1
dev_q = np.max(np.abs(taus * np.array([dA_dtau(t) for t in taus]) / np.array([A(t) for t in taus]) - q_of_z))
print(f"5. max |tau dA/dtau / A| for 0 <= z <= 3: {homot:.3f} (0 for a homothety); "
      f"max |d ln A/d ln tau - q_app(z)|: {dev_q:.1e}; q_app(0) = {q_of_z[0]:.4f}")


def P(x):
    """Spatial projection of the theorem as a map of distances: g distance tau0 ln(1+z) -> D_app(z)."""
    return D_app(np.exp(x / TAU0) - 1)


for zt in (0.5, 1.0, 2.0):
    d = D_app(zt)
    print(f"6. z = {zt}: D_app {d:.4f}, projection applied on top of the lapse {P(d):.4f} "
          f"({100 * (P(d) / d - 1):+.1f} %); g distance tau0 ln(1+z) {np.log(1 + zt):.4f}")

assert dev_z < 1e-8 and dev_H < 2e-4 and dev_D < 1e-6
assert abs(age - F_T * TAU0) < 1e-6 and homot > 0.1 and dev_q < 1e-12 and abs(q_of_z[0] - Q_APP) < 1e-6
assert all(P(D_app(zt)) > D_app(zt) * 1.01 for zt in (0.5, 1.0, 2.0))
print("ok")
