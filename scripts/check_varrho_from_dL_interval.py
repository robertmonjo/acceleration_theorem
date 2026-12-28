# -*- coding: utf-8 -*-
"""Which interval for varrho does the (J_2, J_3) luminosity-distance route give?

Chain, at k = 1 (gamma_k = pi/3), with the optical base distance D_M (q_base = 0,
j_base = k - 1) and D_app = D_M F(d)/d, so that d_L = (1+z) D_app:
    J_2 = 1/2 + c_1              ->  c_1 = J_2 - 1/2 = -q_app/2
    J_3 = c_2 - k/6              ->  c_2 = J_3 + k/6
and the jet lemma gives j_app = k - 1 - 2c_1 + 12c_1^2 - 6c_2, so
    c_2 = (k - 1 - 2c_1 + 12c_1^2 - j_app)/6
Inverting c_2 = f(c_1) of the manuscript:
    varrho = 2 gamma_k (c_2 - c_1^2/2 - k w_3) / (sqrt(k) c_1)
so varrho depends on j_app and w_3 only through j_app + 6k w_3.
"""
import numpy as np
import sympy as sp
from constants import OM_DESI_BAO, OM_PANTHEON, OM_PLANCK

GK = np.pi / 3.0            # k = 1
K = 1.0
VARPI = 2.0 + 3.0 * np.sqrt(K) / GK
W3_CRIT = ((K - 2.0) / 6.0 - VARPI**2 / 216.0) / K      # the double root, optical base
C1_STAR = 1.0 / 9.0 + np.sqrt(K) / (6.0 * GK)


def c1_of_q(q):
    return -q / 2.0


def c2_of_qj(q, j):
    c1 = c1_of_q(q)
    return (K - 1.0 - 2.0 * c1 + 12.0 * c1**2 - j) / 6.0


def varrho(q, j, w3):
    c1 = c1_of_q(q)
    c2 = c2_of_qj(q, j)
    return 2.0 * GK * (c2 - 0.5 * c1**2 - K * w3) / (np.sqrt(K) * c1)


def q_of_Om(Om):
    """Flat LCDM without radiation: q_0 = 3 Om/2 - 1."""
    return 1.5 * Om - 1.0


# the J_2, J_3 dictionary, symbolically: d_L = (1+z) D_app with D_M(z) = z - z^2/2 + (1/2 - k/6) z^3
z, c1s, c2s, ks = sp.symbols("z c_1 c_2 k")
B2, B3 = sp.Rational(-1, 2), sp.Rational(1, 2) - ks / 6
Dapp = z + (B2 + c1s) * z**2 + (B3 + 2 * c1s * B2 + c2s) * z**3
dL = sp.expand((1 + z) * Dapp)
assert sp.expand(dL.coeff(z, 2) - (sp.Rational(1, 2) + c1s)) == 0
assert sp.expand(dL.coeff(z, 3) - (c2s - ks / 6)) == 0

# the three w_3 values the corpus puts on the table
W3 = {
    "identity   (sigma -> inf)": 0.0,
    "PRD2018 b  (u_0 = 2)": -1.0 / 12.0,
    "Omega_r = 0 (w_3 crit)": W3_CRIT,
}
assert abs(W3_CRIT + 0.276232) < 1e-6

print("=" * 80)
print("A) Anchor: flat LCDM has j_0 = 1 EXACTLY, whatever Omega_m is")
print("=" * 80)
print("   (the jerk of flat LCDM is independent of Omega_m, which makes this route useful)")
print("   %-26s %9s %9s %9s %9s" % ("Omega_m", "q_app", "c_1", "c_2", ""))
for nom, Om in [("Planck 2018", OM_PLANCK), ("DESI DR2 BAO", OM_DESI_BAO), ("Pantheon+", OM_PANTHEON)]:
    q = q_of_Om(Om)
    print("   %-26s %9.4f %9.4f %9.4f" % ("%s  %.4f" % (nom, Om), q, c1_of_q(q), c2_of_qj(q, 1.0)))
    # j = 1 with q = 3 Om/2 - 1 is the radiation-free locus c_2 = 2c_1^2 - c_1/3 + (k-2)/6
    c1 = c1_of_q(q)
    assert abs(c2_of_qj(q, 1.0) - (2 * c1**2 - c1 / 3 + (K - 2) / 6)) < 1e-12

# the contact point: on the locus, at c_1^*, the critical envelope returns varrho = 1
Om_star = 2.0 * (1.0 - 2.0 * C1_STAR) / 3.0
assert abs(Om_star - 0.306312) < 1e-6
assert abs(varrho(q_of_Om(Om_star), 1.0, W3_CRIT) - 1.0) < 1e-12

# varrho depends on (j, w_3) only through j + 6k w_3
for dj in (-0.7, 0.3, 1.1):
    assert abs(varrho(q_of_Om(OM_PLANCK), 1.0 + dj, W3_CRIT - dj / (6 * K))
               - varrho(q_of_Om(OM_PLANCK), 1.0, W3_CRIT)) < 1e-12

print("\n" + "=" * 80)
print("B) varrho with j = 1 (flat LCDM), for the three w_3")
print("=" * 80)
print("   %-28s %10s %10s %10s" % ("w_3", f"Om={OM_DESI_BAO}", f"Om={OM_PLANCK}", f"Om={OM_PANTHEON}"))
for nom, w3 in W3.items():
    row = [varrho(q_of_Om(Om), 1.0, w3) for Om in (OM_DESI_BAO, OM_PLANCK, OM_PANTHEON)]
    print("   %-28s %10.4f %10.4f %10.4f" % ("%s  %+.4f" % (nom, w3), *row))
    if w3 != W3_CRIT:
        assert all(v < 0 for v in row)          # identity and PRD (b): no positive shape

print("\n   >>> With w_3 = w_3^crit and the Planck Omega_m, varrho = %.4f <<<"
      % varrho(q_of_Om(OM_PLANCK), 1.0, W3_CRIT))
lo, hi = -1.0, 1.0
for _ in range(200):                         # bisection on w_3 for varrho = 1
    mid = (lo + hi) / 2
    if varrho(q_of_Om(OM_PLANCK), 1.0, mid) > 1.0:
        lo = mid
    else:
        hi = mid
w3_for_1 = (lo + hi) / 2
print("   the w_3 that would give varrho = 1 exactly is %.7f , against w_3^crit = %.7f"
      % (w3_for_1, W3_CRIT))
print("   difference: %.2e" % abs(w3_for_1 - W3_CRIT))
assert abs(varrho(q_of_Om(OM_PLANCK), 1.0, w3_for_1) - 1.0) < 1e-9
assert abs(w3_for_1 - W3_CRIT) < 1e-3

print("\n" + "=" * 80)
print("C) The weak link: j is NOT well measured. Sensitivity of varrho to j")
print("=" * 80)
print(f"   Omega_m = {OM_PLANCK} fixed, w_3 = w_3^crit")
print("   %10s %12s %12s" % ("j", "c_2", "varrho"))
for j in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0]:
    print("   %10.2f %12.5f %12.4f" % (j, c2_of_qj(q_of_Om(OM_PLANCK), j), varrho(q_of_Om(OM_PLANCK), j, W3_CRIT)))
dvdj = (varrho(q_of_Om(OM_PLANCK), 1.01, W3_CRIT)
        - varrho(q_of_Om(OM_PLANCK), 0.99, W3_CRIT)) / 0.02
print("   d(varrho)/dj = %.4f   =>  an uncertainty of +-1 in j moves varrho by +-%.2f"
      % (dvdj, abs(dvdj)))
# exact: d varrho / dj = -gamma_k / (3 sqrt(k) c_1)
assert abs(dvdj + GK / (3 * np.sqrt(K) * c1_of_q(q_of_Om(OM_PLANCK)))) < 1e-9

print("\n" + "=" * 80)
print("D) The interval, and what it depends on")
print("=" * 80)
vals = [varrho(q_of_Om(Om), j, w3)
        for Om in (OM_DESI_BAO, OM_PLANCK, OM_PANTHEON) for j in (1.0,) for w3 in W3.values()]
print("   with j = 1 fixed and the three w_3   :  varrho in [%.3f, %.3f]" % (min(vals), max(vals)))
vals_j = [varrho(q_of_Om(OM_PLANCK), j, w3) for j in (0.5, 1.0, 1.5) for w3 in W3.values()]
print("   adding j in [0.5, 1.5]               :  varrho in [%.3f, %.3f]" % (min(vals_j), max(vals_j)))
print()
print("   For contrast, the tangency route of Table tab:varrho gives varrho in [0.8695, 1.0415].")
print("   => the d_L route is NOT narrower: it trades the tangency hypothesis for")
print("      knowing w_3 AND measuring j, and j is exactly what is not well measured.")
assert max(vals) - min(vals) > 1.0415 - 0.8695
assert max(vals_j) - min(vals_j) > 1.0415 - 0.8695

print("\n" + "=" * 80)
print("E) Read the other way round: what does varrho = 1 require?")
print("=" * 80)
print("   %10s %14s" % ("j", "w_3 for varrho=1"))
need = []
for j in [0.5, 1.0, 1.5, 2.0]:
    lo, hi = -2.0, 2.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if varrho(q_of_Om(OM_PLANCK), j, mid) > 1.0:
            lo = mid
        else:
            hi = mid
    need.append((j, (lo + hi) / 2))
    print("   %10.2f %14.6f" % (j, (lo + hi) / 2))
# the required w_3 moves with j exactly as -j/(6k): only the combination is fixed
for (ja, wa), (jb, wb) in zip(need, need[1:]):
    assert abs((wb - wa) + (jb - ja) / (6 * K)) < 1e-9
print("   So varrho = 1 does not fix w_3 by itself: it fixes the COMBINATION (j, w_3).")
print("\nALL CHECKS PASSED.")
