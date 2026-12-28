"""A lapse that is homothetic at the observer and equal to the integrated time from a redshift z_b < 0.07 on: the
acceleration split between the spatial projection and the clocks (Appendix app:densities), with the local results of
the theorem and a finite acoustic horizon.

ds^2 = A(tau)^2 dtau^2 - tau^2 (dchi^2 + S(chi)^2 dOmega^2), tau0 = 1, z = tau0/tau - 1 (the redshift does not depend
on A, check_lapse_continuation.py). Clocks: H_A = (1+z)/(tau0 A). Radial coordinate: chi_A(z) = int_0^z A dz'/(1+z').
The areal function S is fixed by the distances, tau0 S(chi_A(z)) = D_app(z), so the apparent history is applied once
whatever A is. A = 1 is the theorem (homothetic, clocks of g'); A = A_app = (1+z)/(tau0 H_app) is the integrated time
(S = identity). The split lapse joins them through the standard C-infinity cutoff
  psi(x) = f(x)/(f(x) + f(1 - x)),  f(x) = exp(-1/x) for x > 0 and 0 otherwise,
  W(z) = psi((z - z_a)/(z_b - z_a)),  z_a = z_b/5,  A(z) = W(z) A_app(z) + 1 - W(z),
so that A = 1 exactly for z <= z_a and A = A_app exactly for z >= z_b, with W of class C-infinity everywhere.
Conditions checked:
  (o) at z_b = 0.05: A equals A_app to the last bit for every z >= z_b (the chronometers start at z = 0.07), A = 1
      for z <= z_a, so q_A = d ln A/d ln tau and R_uu = 3 q_A H_A^2 vanish on a neighbourhood of the observer with all
      their derivatives; in the junction q_A falls below q_app(z), the transient of the remark;
  (a) local results: for a lapse with A - 1 = O(z^m), S differs from the S of A = 1 at O(chi^(m+1)). The power family
      A - 1 = (A_app - 1) u/(1 + u), u = (z/z_t)^n, has m = n + 1 and shows the order; the cutoff has every m, and its
      S is that of g' exactly below z_a. With A = A_app the difference is O(chi^2): q_app would come from the clocks;
  (b) finite acoustic horizon: r_s = int_{z*}^inf c_s A dz/(1+z) diverges for A = 1; with the cutoff, z_b < z*, it is
      the integrated-time horizon exactly, so theta* at fixed D_M(z*) is that of the integrated time;
  (c) chronometers: H_A shape (1+z)/A, GLS with the full covariance, as a function of z_b; for z_b <= 0.07 the fit is
      that of the apparent reading exactly;
  (d) joint full chi2 of ladder, chronometers and the hyperconical CMB (67.80 +- 0.34), as in check_clock_viewpoints.py:
      flat within 1 for z_b <= 0.5, at least 9 higher for 0.75 <= z_b <= 3.
The CMB value is taken from the pipeline, whose background is the integrated time at all z, which the cutoff
reproduces for every z_b < z*. The low-z ISW is not recomputed. H_app: flat LCDM osculating the theorem,
Omega_m = 2(1 + q_app)/3, plus radiation for (b). The two readings of the ladder are in check_ladder_readings.py.
"""
import csv
from pathlib import Path
from constants import (AGE_GC, H0_HMG_CMB, H0_LADDER, KM_S_MPC_PER_INV_GYR, OMBH2_PLANCK, OMEGA_GAMMA_H2,
                       OMEGA_R_H2, OM_APP, Q_APP, SIG_AGE_GC, SIG_H0_HMG_CMB, SIG_H0_LADDER, T0_APP,
                       Z_STAR_PLANCK)

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[1]
rows = list(csv.DictReader(open(ROOT / "data" / "cc_chronometers.csv", encoding="utf-8")))
zc = np.array([float(r["z"]) for r in rows])
Hc = np.array([float(r["H"]) for r in rows])
Ci = np.linalg.inv(np.loadtxt(ROOT / "data" / "cc_covariance.csv", delimiter=","))
assert len(zc) == 38 and zc.min() == 0.07

GYR = KM_S_MPC_PER_INV_GYR
LADDER, S_LADDER = H0_LADDER, SIG_H0_LADDER
H_HMG, S_HMG = H0_HMG_CMB, SIG_H0_HMG_CMB
T_GC, S_GC = AGE_GC, SIG_AGE_GC
OM = OM_APP
OL = 1 - OM
F_T = T0_APP
H_REF = 0.68                                    # reference h that turns omega_r into Omega_r
OMEGA_R = OMEGA_R_H2 / H_REF ** 2               # photons and massless neutrinos
OMB, OMG = OMBH2_PLANCK, OMEGA_GAMMA_H2
Z_STAR = Z_STAR_PLANCK
Z_B = 0.05


def gls(E):
    a = E @ Ci @ E
    h = (E @ Ci @ Hc) / a
    r = Hc - h * E
    return float(h), float(1 / np.sqrt(a)), float(r @ Ci @ r)


def pull(a, b):
    return (a[0] - b[0]) / np.hypot(a[1], b[1])


def E(z, rad=False):
    return np.sqrt(OM * (1 + z) ** 3 + OL + (OMEGA_R * (1 + z) ** 4 if rad else 0.0))


def A_app(z, rad=False):
    return (1 + z) / E(z, rad)


def f_bump(x):
    x = np.asarray(x, float)
    return np.where(x > 0, np.exp(-1 / np.where(x > 0, x, 1.0)), 0.0)


def W(z, zb):
    """Exact smooth cutoff: 0 for z <= zb/5, 1 for z >= zb; zb = 0 gives A_app, zb = inf gives A = 1."""
    z = np.asarray(z, float)
    if zb == 0:
        return np.ones_like(z)
    if np.isinf(zb):
        return np.zeros_like(z)
    za = zb / 5
    x = (z - za) / (zb - za)
    return f_bump(x) / (f_bump(x) + f_bump(1 - x))


def A(z, zb, rad=False):
    w = W(z, zb)
    return w * A_app(z, rad) + (1 - w)


def A_pow(z, zt, n):
    u = (np.asarray(z, float) / zt) ** n
    return 1 + (A_app(z) - 1) * u / (1 + u)


def D_app(z):
    return quad(lambda x: 1 / E(x), 0, z, epsabs=1e-14, epsrel=1e-13)[0]


def chi_of(Af, z):
    return quad(lambda x: Af(x) / (1 + x), 0, z, epsabs=1e-15, epsrel=1e-13)[0]


# (o) the junction at z_b = 0.05
za = Z_B / 5
z_hi = np.concatenate([np.linspace(Z_B, 3, 30001), zc, np.geomspace(3, 1e8, 2001)])
assert np.array_equal(A(z_hi, Z_B), A_app(z_hi)) and np.array_equal(A(z_hi, Z_B, True), A_app(z_hi, True))
z_lo = np.linspace(0, za, 2001)
assert np.array_equal(A(z_lo, Z_B), np.ones_like(z_lo))


def q_A(z, zb, h=1e-7):
    """q_A = d ln A/d ln tau = -(1+z) d ln A/dz."""
    return -(1 + z) * (np.log(A(z + h, zb)) - np.log(A(z - h, zb))) / (2 * h)


def q_app(z, h=1e-7):
    return -(1 + z) * (np.log(A_app(z + h)) - np.log(A_app(z - h))) / (2 * h)


def R_uu(z, zb):
    return 3 * q_A(z, zb) * ((1 + z) / A(z, zb)) ** 2


z_obs = np.linspace(1e-6, za - 1e-6, 400)
assert np.all(q_A(z_obs, Z_B) == 0) and np.all(R_uu(z_obs, Z_B) == 0)   # R_uu and every derivative vanish near z = 0
z_j = np.linspace(za, Z_B, 4001)
gap = q_A(z_j, Z_B) - q_app(z_j)
k = int(np.argmin(gap))
print(f"(o) z_b = {Z_B}, z_a = {za}: A = A_app bit for bit on {z_hi.size} redshifts >= z_b, A = 1 on [0, z_a]; "
      f"R_uu = 0 on [0, z_a]; in the junction min q_A = {q_A(z_j, Z_B).min():.3f} at z = {z_j[k]:.4f}, where "
      f"q_app = {q_app(z_j[k]):.3f}")
assert gap.min() < -0.5 and q_A(z_j, Z_B).min() < Q_APP - 0.5

# (a) jet of S in the radial coordinate
print("\n(a) |S(chi) - S_homothetic(chi)| at small chi, local power p (difference ~ chi^p)")
jet = {}
for label, Af in (("A = A_app", lambda x: A_app(x)), ("power n = 1, z_t = 1", lambda x: A_pow(x, 1.0, 1)),
                  ("power n = 2, z_t = 1", lambda x: A_pow(x, 1.0, 2)),
                  ("power n = 3, z_t = 1", lambda x: A_pow(x, 1.0, 3))):
    zs = np.array([0.004, 0.008])
    xs = np.array([chi_of(Af, z) for z in zs])
    diff = np.array([abs(D_app(z) - D_app(np.expm1(x))) for z, x in zip(zs, xs)])
    jet[label] = np.log(diff[1] / diff[0]) / np.log(xs[1] / xs[0])
    print(f"  {label:22s} p = {jet[label]:.2f}")
cut_diff = max(abs(D_app(z) - D_app(np.expm1(chi_of(lambda x: A(x, Z_B), z)))) for z in (0.004, 0.008))
print(f"  cutoff z_b = {Z_B}         |difference| below z_a = {cut_diff:.1e}")
assert cut_diff < 1e-15

# (b) acoustic horizon
def cs(z):
    return 1 / np.sqrt(3 * (1 + 3 * OMB / (4 * OMG * (1 + z))))


def r_s(zb, zmax):
    f = lambda lz: cs(np.expm1(lz)) * A(np.expm1(lz), zb, rad=True)   # dz/(1+z) = d ln(1+z)
    return quad(f, np.log1p(Z_STAR), np.log1p(zmax), limit=400, epsabs=1e-14, epsrel=1e-12)[0]


print("\n(b) acoustic horizon (tau0 units), upper limits 1e8 and 1e12; ratio to the integrated time")
rs_ref = r_s(0, 1e12)
horizon = {}
for label, zb in (("A = 1 (homothetic)", np.inf), ("A = A_app", 0), ("cutoff z_b = 0.05", Z_B),
                  ("cutoff z_b = 1", 1.0), ("cutoff z_b = 30", 30.0)):
    a, b = r_s(zb, 1e8), r_s(zb, 1e12)
    horizon[label] = (a, b)
    print(f"  {label:22s} {a:.6g}  {b:.6g}  ratio {b / rs_ref:.12f}")

# (c), (d) chronometers and joint chi2
print("\n(c)-(d) chronometers with H_A = (1+z)/(tau0 A); joint with ladder and hyperconical CMB")
print("   z_b    H0_CC        chi2_CC  ladder   CMB    joint 1/tau0  full chi2   clock age/tau0  GC pull")
grid = {}
lad = (LADDER, S_LADDER)
for zb in (0, 0.05, 0.07, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, np.inf):
    h, s, c2 = gls((1 + zc) / A(zc, zb))
    g = lambda x: A(x, zb) / (1 + x) ** 2
    if 0 < zb < np.inf:
        fage = quad(g, 0, zb / 5)[0] + quad(g, zb / 5, zb, limit=200)[0] + quad(g, zb, np.inf, limit=200)[0]
    else:
        fage = quad(g, 0, np.inf, limit=200)[0]

    def q(x):
        age = fage * GYR / x
        return ((x - LADDER) / S_LADDER) ** 2 + ((x - h) / s) ** 2 + ((x - H_HMG) / S_HMG) ** 2 \
            + min(0.0, (age - T_GC) / S_GC) ** 2
    x = minimize_scalar(q, bounds=(50, 90), method="bounded", options={"xatol": 1e-9}).x
    grid[zb] = (h, s, c2, q(x) + c2, fage)
    print(f"  {zb:5.2f}  {h:6.2f} +- {s:4.2f}  {c2:6.2f}  {pull(lad, (h, s)):+6.2f}  "
          f"{pull((H_HMG, S_HMG), (h, s)):+5.2f}  {x:8.2f}  {q(x) + c2:9.2f}  {fage:12.4f}  "
          f"{(fage * GYR / x - T_GC) / S_GC:+6.2f}")

# assertions
assert jet["A = A_app"] < 2.3 and jet["power n = 1, z_t = 1"] < 3.3 and jet["power n = 2, z_t = 1"] > 3.7
a1, b1 = horizon["A = 1 (homothetic)"]
assert b1 - a1 > 1.0                                   # grows with ln(z_max): infinite horizon
for k in ("A = A_app", "cutoff z_b = 0.05", "cutoff z_b = 1", "cutoff z_b = 30"):
    a, b = horizon[k]
    assert abs(b / a - 1) < 1e-4                       # converged (tail ~ 1/z_max): finite horizon
    assert b == rs_ref                                 # z_b < z*: the integrated-time horizon exactly
assert abs(grid[0][2] - 23.77) < 0.05 and abs(grid[np.inf][2] - 25.85) < 0.05
assert grid[0.05][:3] == grid[0][:3] and grid[0.07][:3] == grid[0][:3]   # z_b <= 0.07: the apparent reading exactly
best = min(grid[zb][3] for zb in grid)
early = [zb for zb in grid if zb <= 0.5]
late = [zb for zb in grid if 0.75 <= zb < np.inf]
print(f"joint chi2: {best:.2f} to {max(grid[zb][3] for zb in early):.2f} for z_b <= 0.5, at least "
      f"{min(grid[zb][3] for zb in late):.2f} for 0.75 <= z_b <= 3, {grid[np.inf][3]:.2f} for A = 1")
assert max(grid[zb][3] for zb in early) - best < 1.0 and min(grid[zb][3] for zb in late) - best > 9
assert abs(grid[0][4] - F_T) < 1e-4 and abs(grid[np.inf][4] - 1.0) < 1e-4 and abs(grid[0.05][4] - F_T) < 1e-3
print("ok")
