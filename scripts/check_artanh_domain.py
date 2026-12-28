# -*- coding: utf-8 -*-
"""The domain of the artanh envelope: it does not reach the edge of the chart.

The envelope of the critical witness is `cal_F(u) = u_* artanh(u/u_*)`, which is **defined
only for `u < u_*`**. With a pole at the edge, `gamma_0 = gamma_k`, the projection factor
diverges, so

    u(gamma') = gamma' (1 - gamma'/gamma_k)^{-alpha}  ->  infinity   as gamma' -> gamma_k .

There is then a `d_*` strictly inside the chart where `u` reaches `u_*`, and the
identification with this envelope is **not defined beyond it**. The restriction is one of
**domain**, not of sign: where it is defined, `q_sec < 0`, as checked by
`check_qsec_published_maps.py`.

This script computes the two numbers quoted in the manuscript.
"""
import numpy as np
from scipy.optimize import brentq

K = 1.0
GAMMA_K = np.arccos(1.0 - K / 2.0)            # pi/3 at k = 1
U_STAR = 6 * np.pi * np.sqrt(2) / np.sqrt(32 * np.pi**2 - 36 * np.pi - 81)
BAR = "=" * 78

assert abs(GAMMA_K - np.pi / 3) < 1e-12, GAMMA_K
assert abs(U_STAR - 2.41611332) < 1e-7, U_STAR


def u_of_gamma(g, alpha, g0=GAMMA_K):
    """u = gamma' Delta^alpha with Delta = (1 - gamma'/gamma_0)^{-1}."""
    return g * (1.0 - g / g0) ** (-alpha)


def d_star(alpha):
    """The `d` where `u` reaches `u_*`; beyond it the artanh envelope is undefined."""
    f = lambda g: u_of_gamma(g, alpha) - U_STAR
    # u is increasing and diverges at gamma_k, and u(0+) = 0 < u_*
    lo, hi = 1e-12, GAMMA_K * (1 - 1e-12)
    assert f(lo) < 0 < f(hi), (f(lo), f(hi))
    g = brentq(f, lo, hi, xtol=1e-14, rtol=1e-15)
    return g / np.sqrt(K)


d_max = GAMMA_K / np.sqrt(K)

print(BAR)
print("k = 1,  d_max = gamma_k/sqrt(k) = %.6f,  u_* = %.9f" % (d_max, U_STAR))
print(BAR)
print()
print("  alpha    d_*        fraction of the chart")
print("  " + "-" * 44)

results = {}
for alpha in (0.5, 1.0):
    ds = d_star(alpha)
    results[alpha] = ds
    print("  %-7.1f  %.6f   %.1f %%" % (alpha, ds, 100 * ds / d_max))

# monotonicity: the larger the exponent, the sooner the ceiling is hit
assert results[1.0] < results[0.5] < d_max

# exact values, confirmed to 40 digits with mpmath.findroot
assert abs(results[0.5] - 0.9014307167) < 1e-9, results[0.5]
assert abs(results[1.0] - 0.7305575640) < 1e-9, results[1.0]

# by contrast, with no pole at the edge the envelope DOES reach it: gamma_0 = pi, alpha = 1
u_edge = u_of_gamma(d_max * np.sqrt(K) * (1 - 1e-12), 1.0, g0=np.pi)
print()
print("  no pole at the edge (gamma_0 = pi, alpha = 1): u at the edge = %.6f < u_* : %s"
      % (u_edge, u_edge < U_STAR))
assert u_edge < U_STAR, u_edge

print()
print("  => the caveat comes EXCLUSIVELY from the edge pole with the artanh envelope.")
print("\nALL CHECKS PASSED.")
