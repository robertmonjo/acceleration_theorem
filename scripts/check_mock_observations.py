# -*- coding: utf-8 -*-
"""Mock a real observation (SNe Ia and CMB) with a map whose c_1 vanishes EXACTLY.

The gamma' -> 0 limit is not what an observation probes.  What is measured at epsilon >> 0
still yields acceleration.  The check below uses the exact chain of the manuscript, with no
series expansion anywhere.

k = 1, nu = 1, t_0 = 1:
    r' = sin g ,  b = cos g ,  A = 2 cos g - 1 ,  A + r'^2 = cos g (2 - cos g)
    log(1+z) = int_0^g dg'' / ( sin g'' + sqrt(cos g''(2-cos g'')) )  -  (1/2) log A(g)
    d = g                                  (Eq. ddef, k=1)
    D_obs = F(d) = env( d * Delta(d)^alpha )
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, least_squares
from constants import Z_STAR_PLANCK

gk = np.pi / 3.0
alpha = 1.0
W3 = -1.0 / 12.0                      # power class
U0 = np.sqrt(-1.0 / (3.0 * W3))       # = 2, arctan envelope


def Delta(g):
    """Even Delta: Delta'(0) = 0, hence c_1 = 0 EXACTLY.  The counterexample."""
    return 1.0 / (1.0 - (g / gk) ** 2)


def env(u):
    return U0 * np.arctan(u / U0)


def F(d):
    return env(d * Delta(d) ** alpha)


def _integrand(g):
    c = np.cos(g)
    return 1.0 / (np.sin(g) + np.sqrt(c * (2.0 - c)))


def z_of_g(g):
    I = quad(_integrand, 0.0, g, limit=200)[0]
    return np.exp(I - 0.5 * np.log(2.0 * np.cos(g) - 1.0)) - 1.0


def g_of_z(z):
    return brentq(lambda g: z_of_g(g) - z, 1e-12, gk - 1e-14, xtol=1e-15, rtol=1e-15)


# ---- checks on the chain ---------------------------------------------------------
assert abs(z_of_g(1e-6) - 1e-6) < 1e-11, "dz/dg = 1 at the observer"
c1_num = (F(1e-5) - 1e-5) / 1e-5 ** 2
print("numerical c_1 of the full map = %+.3e   (must be ~0)" % c1_num)
assert abs(c1_num) < 1e-3
print("q_app = -2 c_1 = %+.3e  ->  the THEOREM at the observer gives no acceleration.\n" % (-2 * c1_num))

print("=" * 78)
print("WHERE THE OBSERVATIONS FALL ON THE PLOT  (gamma_k = pi/3 = %.6f)" % gk)
print("=" * 78)
print("  %-22s %8s   %9s  %9s   %8s" % ("observation", "z", "gamma'", "g/gamma_k", "Delta"))
for nom, z in [("SNe Ia, nearby", 0.01), ("SNe Ia, Pantheon+ peak", 0.3),
               ("SNe Ia, distant", 1.0), ("SNe Ia, limit (JWST)", 2.26),
               ("BAO Lyman-alpha", 2.33), ("CMB, last scattering", Z_STAR_PLANCK)]:
    g = g_of_z(z)
    print("  %-22s %8.2f   %9.6f  %9.6f   %8.3f" % (nom, z, g, g / gk, Delta(g)))

# ---- SNe Ia: real fit, distance modulus with H_0 marginalized -----------------
print("\n" + "=" * 78)
print("SNe Ia MOCK:  flat LCDM fitted to mu(z) = 5 log10(d_L) + const")
print("  (the free constant marginalizes H_0 and the absolute magnitude, as usual)")
print("=" * 78)


def d_lcdm(z, Om):
    return np.array([quad(lambda x: 1.0 / np.sqrt(Om * (1 + x) ** 3 + 1 - Om),
                          0.0, zi)[0] for zi in np.atleast_1d(z)])


def fit_sne(zmin, zmax, n=60):
    z = np.linspace(zmin, zmax, n)
    g = np.array([g_of_z(zi) for zi in z])
    mu_obs = 5.0 * np.log10((1.0 + z) * F(g))

    def res(p):
        Om, off = p
        return mu_obs - (5.0 * np.log10((1.0 + z) * d_lcdm(z, Om)) + off)

    sol = least_squares(res, [0.3, 0.0], bounds=([1e-4, -5.0], [1.0, 5.0]))
    Om = sol.x[0]
    rms = np.sqrt(np.mean(sol.fun ** 2))
    return Om, 1.5 * Om - 1.0, rms


print("  %-26s %8s  %9s  %10s" % ("z window", "Omega_m", "q_0 fit", "rms (mag)"))
for lo, hi, etq in [(0.01, 0.15, "z < 0.15  (nearby)"),
                    (0.01, 0.50, "z < 0.5"),
                    (0.01, 1.10, "z < 1.1   (DES-SN5YR)"),
                    (0.01, 2.26, "z < 2.26  (Pantheon+)")]:
    Om, q0, rms = fit_sne(lo, hi)
    print("  %-26s %8.4f  %+9.4f  %10.4f  %s"
          % (etq, Om, q0, rms, "ACCELERATION" if q0 < 0 else "deceleration"))
    assert q0 < 0.0, "window %s should give acceleration" % etq

print("\n  Contrast: the BASE comparator (no identification, F = id) gives")
_saved = F
F = lambda d: d                                          # noqa: E731
Om, q0, rms = fit_sne(0.01, 1.10)
print("  %-26s %8.4f  %+9.4f  %10.4f" % ("z < 1.1, map = identity", Om, q0, rms))
F = _saved
print("  => q_base = 0 corresponds to Omega_m = 2/3 = 0.6667.  The fit lands near it,")
print("     and the residual says how far the shape departs, not just the jet.")

# ---- CMB: the acoustic scale --------------------------------------------------
print("\n" + "=" * 78)
print(f"CMB MOCK:  comoving distance to last scattering, z = {Z_STAR_PLANCK}")
print("=" * 78)
zcmb = Z_STAR_PLANCK
gcmb = g_of_z(zcmb)
Dcmb = F(gcmb)
print("  gamma'(z_cmb)            = %.9f   (%.3e short of gamma_k)" % (gcmb, gk - gcmb))
print("  d base (unprojected)     = %.6f" % gcmb)
print("  D_obs = F(d)             = %.6f   (+%.2f %% above the base)"
      % (Dcmb, 100 * (Dcmb / gcmb - 1)))
Om_cmb = brentq(lambda Om: d_lcdm(zcmb, Om)[0] - Dcmb, 0.05, 0.999)
print("  Omega_m that LCDM would need for the SAME distance: %.4f" % Om_cmb)
print("  corresponding q_0: %+.4f   %s" % (1.5 * Om_cmb - 1.0,
                                           "ACCELERATION" if 1.5 * Om_cmb - 1 < 0 else "decel."))
assert 1.5 * Om_cmb - 1.0 < 0.0

print("\n" + "=" * 78)
print("CONCLUSION: c_1 = 0 exactly, q_app = 0 in the theorem, and yet EVERY finite")
print("observation window returns q < 0.  The magnitude is set by c_2, not c_1.")
print("=" * 78)
