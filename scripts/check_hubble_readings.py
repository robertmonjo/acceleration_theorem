"""Hubble constant returned by a flat LCDM fit when the comoving clocks follow H = H0 (1+z), and the joint
tension of the distance ladder, the chronometers and Planck under three readings of the Planck numbers.

Data: data/cc_chronometers.csv, 38 differential-age measurements, and data/cc_covariance.csv, their covariance
(sources in check_chronometers.py).

External values:
  distance ladder  H0 = 73.04 +- 1.04 km/s/Mpc                     Riess et al. 2022, ApJL 934, L7
  Planck 2018      H0 = 67.36 +- 0.54 km/s/Mpc, Omega_m = 0.3153,
                   age = 13.797 +- 0.023 Gyr (TT,TE,EE+lowE+lensing) Planck Collaboration 2020, A&A 641, A6
  F_t = t0 H0      0.935881, 0.951745, 0.9663756, 0.9579073, 0.963691, 0.971050
                                                                     Monjo and Campoamor-Stursberg 2023, CQG 40, 195006
  F_t = 0.9585     the flat LCDM osculating the apparent distance of the theorem (Omega_m = 0.3063)

Method.
1. Shape factor. Every fit is linear in H0, so for a shape E(z) the generalised least-squares estimate is
   H0 = (E C^-1 H)/(E C^-1 E). Fitting a flat LCDM shape to the exact coasting values H0 (1+z), at the chronometer
   redshifts and with their covariance, returns H0 times a factor that does not depend on H0. The same factor is
   compared with the ratio of the LCDM and coasting fits to the measured values.
2. Readings. One constant tau0 with 1/tau0 the local H0 of both the clocks and the distances. Each reading maps
   the Planck numbers to 1/tau0 in its own way; tau0 is then fitted to the ladder, the coasting chronometer fit
   and the mapped Planck value, and the minimum chi2 (two degrees of freedom) measures the joint tension.
     intrinsic CMB:    the LCDM analysis of the CMB is wholly intrinsic, 1/tau0 = H0_Planck.
     age as tau0:      the Planck age is the age of the clocks, 1/tau0 = 1/age, and H0_Planck = F_t/tau0.
     ladder as 1/t_app: the Planck age is tau0 and the ladder reads 1/t_app = 1/(F_t tau0), so that
                       1/tau0 = 73.04 F_t. In the theorem the ladder measures the slope of the distance at z -> 0,
                       which is H_app(0) = 1/tau0; this reading departs from that.
   Without Planck, ladder and chronometers alone give the floor of the tension.
"""
import csv
from pathlib import Path
import numpy as np
from constants import (AGE_PLANCK, FT_MCS2023, H0_LADDER, H0_PLANCK, KM_S_MPC_PER_INV_GYR, OM_APP, OM_PLANCK,
                       SIG_AGE_PLANCK, SIG_H0_LADDER, SIG_H0_PLANCK, T0_APP)

ROOT = Path(__file__).resolve().parents[1]
rows = list(csv.DictReader(open(ROOT/"data"/"cc_chronometers.csv", encoding="utf-8")))
z = np.array([float(r["z"]) for r in rows])
H = np.array([float(r["H"]) for r in rows])
C = np.loadtxt(ROOT/"data"/"cc_covariance.csv", delimiter=",")
assert len(z) == 38 and C.shape == (38, 38)
Ci = np.linalg.inv(C)

GYR = KM_S_MPC_PER_INV_GYR
LADDER, S_LADDER = H0_LADDER, SIG_H0_LADDER
H_PLANCK, S_PLANCK = H0_PLANCK, SIG_H0_PLANCK
AGE, S_AGE = AGE_PLANCK, SIG_AGE_PLANCK
FT_THEOREM, OM_THEOREM = T0_APP, OM_APP


def gls(shape, data):
    """GLS fit of h*shape to data: h, its error, chi2."""
    a = shape @ Ci @ shape
    h = (shape @ Ci @ data)/a
    r = data - h*shape
    return float(h), float(1/np.sqrt(a)), float(r @ Ci @ r)


def lcdm(om):
    return np.sqrt(om*(1 + z)**3 + 1 - om)


def joint(values, sigmas):
    """One common value fitted to independent measurements: mean, error, minimum chi2."""
    v, s = np.array(values), np.array(sigmas)
    w = 1/s**2
    m = (w*v).sum()/w.sum()
    return float(m), float(1/np.sqrt(w.sum())), float((w*(v - m)**2).sum())


f = 1 + z
h_c, s_c, c2_c = gls(f, H)
print(f"chronometers, coasting: H0 = {h_c:.2f} +- {s_c:.2f}, chi2 = {c2_c:.2f}")
assert round(h_c, 1) == 62.7 and round(s_c, 1) == 2.3

print("\n1. Shape factor of a flat LCDM fit")
for label, om in (("Planck", OM_PLANCK), ("osculating", OM_THEOREM)):
    ratio_exact = gls(lcdm(om), f)[0]
    h_l = gls(lcdm(om), H)[0]
    print(f"   Omega_m = {om:.4f} ({label}): exact coasting -> x{ratio_exact:.4f};"
          f" measured LCDM/coasting = {h_l:.2f}/{h_c:.2f} = x{h_l/h_c:.4f}")
om_grid = np.linspace(0.0, 1.0, 10001)
c2_grid = [gls(lcdm(o), f)[2] for o in om_grid]
om_free = om_grid[int(np.argmin(c2_grid))]
ratio_free = gls(lcdm(om_free), f)[0]
print(f"   Omega_m free: best Omega_m = {om_free:.3f}, exact coasting -> x{ratio_free:.4f}")
ratio_p = gls(lcdm(OM_PLANCK), f)[0]
h_implied = H_PLANCK/ratio_p
pull = (h_implied - h_c)/np.hypot(s_c, S_PLANCK/ratio_p)
print(f"   H0_Planck / x{ratio_p:.4f} = {h_implied:.2f}, {pull:+.2f} sigma from the coasting chronometers")
assert round(ratio_p, 4) == 1.0843 and round(gls(lcdm(OM_PLANCK), H)[0]/h_c, 4) == 1.0873
assert round(om_free, 2) == 0.33 and round(ratio_free, 4) == 1.0693 and round(h_implied, 2) == 62.12

print("\n2. Joint tension, one tau0 (two degrees of freedom with Planck, one without)")
m0, e0, c0 = joint([LADDER, h_c], [S_LADDER, s_c])
print(f"   ladder + chronometers: 1/tau0 = {m0:.2f} +- {e0:.2f}, chi2 = {c0:.2f}"
      f" ({(LADDER - h_c)/np.hypot(S_LADDER, s_c):.2f} sigma)")
assert round(c0, 1) == 16.2
inv_age, s_inv_age = GYR/AGE, GYR*S_AGE/AGE**2
readings = {
    "intrinsic CMB": ([LADDER, h_c, H_PLANCK], [S_LADDER, s_c, S_PLANCK]),
    "age as tau0": ([LADDER, h_c, inv_age], [S_LADDER, s_c, s_inv_age]),
}
for ft, lab in [(v, str(v)) for v in FT_MCS2023] + [(FT_THEOREM, f"{FT_THEOREM:.4f}")]:
    readings[f"ladder as 1/t_app, F_t = {lab}"] = ([LADDER*ft, h_c, inv_age], [S_LADDER*ft, s_c, s_inv_age])
for name, (v, s) in readings.items():
    m, e, c2 = joint(v, s)
    pulls = ", ".join(f"{(x - m)/sx:+.2f}" for x, sx in zip(v, s))
    print(f"   {name:34s} 1/tau0 = {m:.2f} +- {e:.2f}, chi2 = {c2:.2f}; pulls (ladder, CC, Planck) = {pulls}")
c2_d2 = joint(*readings["intrinsic CMB"])[2]
c2_d1 = joint(*readings["age as tau0"])[2]
assert c2_d1 < c2_d2 and c2_d1 > c0
print("ok")
