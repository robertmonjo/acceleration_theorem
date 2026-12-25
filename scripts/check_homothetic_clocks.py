"""Chronometers in a homothetic spacetime read H = (1+z)/s_0 whatever the lapse or the areal radius.

Let xi be a homothetic vector field, L_xi g = 2g, whose orbits are the comoving worldlines, and let every clock of a
comoving source run at the rate of its proper time s, counted from the origin. Along a comoving line xi = |xi| U and
|xi| = s, so g(xi, p) is conserved along a null geodesic with tangent p and the frequency measured by a comoving
observer is g(U, p) = g(xi, p)/s. Hence 1 + z = s_0/s_e: the redshift is the ratio of the proper ages of observer and
source, and the differential age of comoving sources gives H(z) := -(1+z)^-1 dz/ds_e = (1+z)/s_0 exactly.

The projected metric g' of the theorem, and any metric A(chi)^2 dtau^2 - tau^2 (dchi^2 + S(chi)^2 dOmega^2) with a
lapse A(chi), A(0) = 1, are of this kind (xi = tau d_tau). The check integrates the radial null geodesic equations of
A(chi)^2 dtau^2 - tau^2 dchi^2 for lapses that are not constant, without using the conserved quantity, and compares
1 + z = omega_e/omega_0 and the chronometer H(z) with s_0/s_e and (1+z)/s_0. A lapse that depends on tau breaks the
homothety, and there the chronometer H(z) departs from (1+z)/s_0.
"""
import numpy as np
from scipy.integrate import solve_ivp, trapezoid

TAU0 = 1.0


def run(A, dA_dtau, dA_dchi, chi_max=1.5, n=4000):
    """Past-directed radial null geodesic from the observer (tau0, chi = 0) of A^2 dtau^2 - tau^2 dchi^2.

    Geodesic equations from L = (A^2 taud^2 - tau^2 chid^2)/2:
      d/dl (A^2 taud) = A A_tau taud^2 - tau chid^2
      d/dl (tau^2 chid) = -A A_chi taud^2
    Returns chi, tau, the measured 1+z = omega_e/omega_0 with omega = g(U,p) = A taud, and the proper age s_e.
    """
    def rhs(l, y):
        tau, chi, P, Q = y                    # P = A^2 taud, Q = tau^2 chid
        a = A(tau, chi)
        taud, chid = P/a**2, Q/tau**2
        return [taud, chid, a*dA_dtau(tau, chi)*taud**2 - tau*chid**2, -a*dA_dchi(tau, chi)*taud**2]

    a0 = A(TAU0, 0.0)
    y0 = [TAU0, 0.0, a0**2*(-1.0/a0), TAU0**2*(1.0/TAU0)]   # taud = -1/A, chid = 1/tau: null, past-directed
    stop = lambda l, y: y[1] - chi_max
    stop.terminal = True
    sol = solve_ivp(rhs, (0, 50), y0, events=stop, rtol=1e-12, atol=1e-14, dense_output=True, max_step=0.01)
    lam = np.linspace(0, sol.t[-1], n)
    tau, chi, P, Q = sol.sol(lam)
    a = np.array([A(t, c) for t, c in zip(tau, chi)])
    omega = a*(P/a**2)                         # g(U, p) with U = d_tau/A
    one_plus_z = omega/omega[0]
    return chi, tau, one_plus_z, a


def proper_age(A, tau, chi, m=4001):
    """s = integral_0^tau A(t, chi) dt along the comoving line at chi."""
    t = np.linspace(0, tau, m)
    return trapezoid([A(x, chi) for x in t], t)


def chronometer_H(one_plus_z, s_e):
    return -np.gradient(one_plus_z, s_e)/one_plus_z


cases = {
    "A = 1": (lambda t, c: 1.0, lambda t, c: 0.0, lambda t, c: 0.0),
    "A = 1 + 0.3 chi^2 - 0.1 chi^3": (lambda t, c: 1 + 0.3*c**2 - 0.1*c**3, lambda t, c: 0.0,
                                     lambda t, c: 0.6*c - 0.3*c**2),
    "A = exp(-0.4 chi)": (lambda t, c: np.exp(-0.4*c), lambda t, c: 0.0, lambda t, c: -0.4*np.exp(-0.4*c)),
}
for name, (A, At, Ac) in cases.items():
    chi, tau, opz, a = run(A, At, Ac)
    s_e = a*tau                                # lapse independent of tau: s = A(chi) tau
    s_0 = A(TAU0, 0.0)*TAU0
    err_z = np.max(np.abs(opz - s_0/s_e))
    H = chronometer_H(opz, s_e)
    err_H = np.max(np.abs(H[20:-20]/(opz[20:-20]/s_0) - 1))
    print(f"{name:32s} z_max = {opz[-1] - 1:.3f}  max|1+z - s0/se| = {err_z:.1e}  max|H s0/(1+z) - 1| = {err_H:.1e}")
    assert err_z < 1e-7 and err_H < 1e-3

# a lapse that depends on tau breaks the homothety
A = lambda t, c: 1 + 0.5*c**2*t
At = lambda t, c: 0.5*c**2
Ac = lambda t, c: c*t
chi, tau, opz, a = run(A, At, Ac, chi_max=1.0)
s_e = np.array([proper_age(A, t, c) for t, c in zip(tau, chi)])
s_0 = TAU0
H = chronometer_H(opz, s_e)
dev = np.max(np.abs(H[20:-20]/(opz[20:-20]/s_0) - 1))
print(f"{'A = 1 + 0.5 chi^2 tau (no homothety)':32s} z_max = {opz[-1] - 1:.3f}  max|H s0/(1+z) - 1| = {dev:.2f}")
assert dev > 0.05
print("ok")
