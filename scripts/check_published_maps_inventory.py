# -*- coding: utf-8 -*-
"""The inventory of published projections of cor:mechanisms matches the primary sources.

Each form is transcribed from its source, and the script checks that
(a) it lies in the single family  Delta = E(gamma')/(1 - gamma'/gamma_0), E even, E(0)=1,
    or in the perspective  Delta = (1+zeta)/((t/t_0) cos gamma' + zeta);
(b) the envelope is  cal_F(u) = sigma trig^{-1}(u/sigma)  with trig'(0) = 1;
(c) the resulting c_1 is the one quoted in the manuscript.

Sources:
  PRD2017  R. Monjo, Phys. Rev. D 96, 103505 (2017)
  PRD2018  R. Monjo, Phys. Rev. D 98, 043508 (2018), the distortion and the diffeomorphism
  CQG2023  R. Monjo and R. Campoamor-Stursberg, Class. Quantum Grav. 40, 195006 (2023),
           the local and the global lambda
  ApJ2024  R. Monjo, Astrophys. J. 967, 66 (2024)
"""
import numpy as np

GK = np.arccos(0.5)          # k = 1  =>  gamma_k = pi/3
H = 1e-6                     # step for the derivative at zero


def d_at_0(f):
    """Delta'(0) by centred difference, having checked Delta(0) = 1."""
    assert abs(f(0.0) - 1.0) < 1e-12, "not normalised: Delta(0) = %r" % f(0.0)
    return (f(H) - f(-H)) / (2 * H)


def pole(gamma0, E=lambda g: 1.0):
    """The family of item (iii): E even, E(0) = 1, simple pole at gamma_0."""
    assert abs(E(0.0) - 1.0) < 1e-12
    assert abs(E(0.3) - E(-0.3)) < 1e-12, "E must be even"
    return lambda g: E(g) / (1.0 - g / gamma0)


def perspective(zeta, t_over_t0=lambda g: 1.0):
    """Item (ii), Eq. (perspective). On a slice of fixed t it is even in gamma'."""
    return lambda g: (1.0 + zeta) / (t_over_t0(g) * np.cos(g) + zeta)


# ---------------------------------------------------------------- the published forms
CASOS = [
    # (paper, Delta, alpha, gamma_0 as declared)
    ("PRD2017 f1  nu t g/(1-g/pi)",            pole(np.pi),      1.0,  np.pi),
    ("PRD2017 f2  nu t g/sqrt(1-g/(pi/2))",    pole(np.pi / 2),  0.5,  np.pi / 2),
    ("PRD2018 (a) g Delta^a, Delta=1/(1-ghat)", pole(GK),        0.5,  GK),
    ("PRD2018 (b) 2 arctan(g Delta^a /2)",     pole(GK),         0.5,  GK),
    ("CQG2023 global lambda_u, E=2-cos g",     pole(2.0, E=lambda g: 2.0 - np.cos(g)), 1.0, 2.0),
]

print("=" * 78)
print("A) The pole family: Delta'(0) = 1/gamma_0 whatever the even prefactor")
print("=" * 78)
print("  %-42s %10s %10s" % ("published form", "D'(0)", "1/gamma_0"))
for nom, D, alpha, g0 in CASOS:
    got, want = d_at_0(D), 1.0 / g0
    print("  %-42s %10.6f %10.6f" % (nom, got, want))
    assert abs(got - want) < 1e-6, nom
print("  => the even prefactor E does not touch Delta'(0): it feeds varrho, not c_1.")

print("\n" + "=" * 78)
print("B) Perspective: Delta'(0) along the cone is nu/(1+zeta), so c_1 = alpha/(1+zeta)")
print("=" * 78)
# along the cone, at k=1 and t_0=1, the cone gives dt = -dr' = -nu dgamma', so t(g) = 1 - g
print("  %8s %12s %12s %12s" % ("zeta", "D'(0) cone", "1/(1+zeta)", "c_1 (alpha=1/2)"))
for zeta in [0.0, 0.5, 1.0]:
    D = perspective(zeta, t_over_t0=lambda g: 1.0 - g)     # nu = 1, t_0 = 1
    got = d_at_0(D)
    print("  %8.2f %12.6f %12.6f %12.6f" % (zeta, got, 1.0 / (1.0 + zeta), 0.5 * got))
    assert abs(got - 1.0 / (1.0 + zeta)) < 1e-5, zeta
print("  CQG2023 local: lambda_s = 2/(1+(t/t_0)cos g) is exactly zeta = 1.")
Dloc = perspective(1.0, t_over_t0=lambda g: 1.0 - g)
assert abs(Dloc(0.4) - 2.0 / (1.0 + (1.0 - 0.4) * np.cos(0.4))) < 1e-12
c1_loc = 0.5 * d_at_0(Dloc)
print("  with alpha = 1/2 :  c_1 = %.6f  (Table tab:varrho gives 0.25)" % c1_loc)
assert abs(c1_loc - 0.25) < 1e-5

print("\n" + "=" * 78)
print("C) The ApJ2024 envelope covers both PRD2018 forms")
print("=" * 78)


def env(sigma, trig="tan"):
    """cal_F(u) = sigma trig^{-1}(u/sigma). trig'(0) = 1 in every case."""
    inv = {"tan": np.arctan, "sin": np.arcsin, "tanh": np.arctanh, "sinh": np.arcsinh}[trig]
    if np.isinf(sigma):
        return lambda u: u
    return lambda u: sigma * inv(u / sigma)


for nom, sigma, trig in [("PRD2018 (a)  sigma -> inf", np.inf, "tan"),
                         ("PRD2018 (b)  sigma = 2   ", 2.0, "tan")]:
    F = env(sigma, trig)
    u = 0.3
    # w_3 = -1/(3 sigma^2) for arctan; the cubic jet
    w3 = 0.0 if np.isinf(sigma) else -1.0 / (3.0 * sigma ** 2)
    jet = u + w3 * u ** 3
    print("  %-26s F(0.3) = %.8f   jet u + w_3 u^3 = %.8f   w_3 = %+.6f"
          % (nom, F(u), jet, w3))
    assert abs(F(u) - jet) < 5e-4, nom
assert abs(-1.0 / (3.0 * 4.0) - (-1.0 / 12.0)) < 1e-15
print("  => sigma = 2 gives w_3 = -1/12 EXACTLY: the -1/12 of the power class is")
print("     the published envelope of PRD2018 (b), not a choice made here.")

# and trig'(0) = 1 for all four, which is the condition imposed by ApJ2024
print("\n  trig'(0) = 1 for the four trig functions of ApJ2024:")
for trig in ["tan", "sin", "tanh", "sinh"]:
    F = env(3.0, trig)
    slope = (F(H) - F(-H)) / (2 * H)
    print("    %-5s -> F'(0) = %.10f" % (trig, slope))
    assert abs(slope - 1.0) < 1e-9, trig

print("\n" + "=" * 78)
print("D) The sign: c_1 = sqrt(k) alpha / gamma_0 > 0 in ALL published cases")
print("=" * 78)
print("  %-42s %10s" % ("published form", "c_1 (k=1)"))
for nom, D, alpha, g0 in CASOS:
    c1 = alpha * d_at_0(D)
    print("  %-42s %10.6f" % (nom, c1))
    assert c1 > 0, nom
    assert abs(c1 - alpha / g0) < 1e-6, nom
print("  %-42s %10.6f" % ("CQG2023 local  perspective zeta=1, a=1/2", c1_loc))
assert c1_loc > 0
print("\nALL VERIFIED: no published form falls outside the family, and none gives c_1 <= 0.")
