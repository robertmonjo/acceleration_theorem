"""Two readings of the distance ladder against the probes that share the Planck data.

In both readings H(0) = 1/tau0 (F'(0) = 1), so the ladder (Riess et al. 2022, 73.04 +- 1.04) is the common slope;
what differs is which tau0 the other probes imply:
  H1  ladder = 1/age_Planck: the Planck age read as tau0 (extrinsic age), compared also with the chronometers read
      with the clocks of g, H = H0 (1 + z);
  H2  ladder = the probes read with the apparent shape E(z), the flat comparator without radiation with
      Omega_m = 2(1 + q_app)/3: the hyperconical CMB (H_HMG(0) = 67.80 +- 0.34, check_clock_viewpoints.py), the
      chronometers with the apparent shape, and the Planck age read as the apparent age F_t tau0.
The hyperconical CMB value and the Planck age come from the same Planck data, so the H2 mean is a diagnostic of the
tension between the ladder and the Planck-based readings, not a combination of independent probes: its mutual chi2 and
its error are not used anywhere else. GLS with the full chronometer covariance, as in check_chronometers_apparent.py.
"""
import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
rows = list(csv.DictReader(open(ROOT / "data" / "cc_chronometers.csv", encoding="utf-8")))
zc = np.array([float(r["z"]) for r in rows])
Hc = np.array([float(r["H"]) for r in rows])
Ci = np.linalg.inv(np.loadtxt(ROOT / "data" / "cc_covariance.csv", delimiter=","))
assert len(zc) == 38

GYR = 977.792
LADDER, S_LADDER = 73.04, 1.04                 # Riess et al. 2022, ApJL 934, L7
AGE, S_AGE = 13.797, 0.023                      # Planck 2018, A&A 641, A6
H_HMG, S_HMG = 67.80, 0.34                      # hyperconical CMB, H_HMG(0) profile (check_clock_viewpoints.py)
Q_APP = -0.540532
OM = 2 * (1 + Q_APP) / 3
OL = 1 - OM
F_T = 2 / (3 * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / OM))


def gls(E):
    a = E @ Ci @ E
    h = (E @ Ci @ Hc) / a
    r = Hc - h * E
    return float(h), float(1 / np.sqrt(a)), float(r @ Ci @ r)


def pull(a, b):
    return (a[0] - b[0]) / np.hypot(a[1], b[1])


cc_g = gls(1 + zc)
cc_app = gls(np.sqrt(OM * (1 + zc) ** 3 + OL))
age_tau0 = (GYR / AGE, GYR * S_AGE / AGE ** 2)
age_app = (F_T * GYR / AGE, F_T * GYR * S_AGE / AGE ** 2)
lad = (LADDER, S_LADDER)

print("Ladder 73.04 +- 1.04 against:")
print(f"  H1 Planck age as tau0  {age_tau0[0]:.2f} +- {age_tau0[1]:.2f}: {pull(lad, age_tau0):+.2f} sigma")
print(f"     chronometers with the clocks of g {cc_g[0]:.2f} +- {cc_g[1]:.2f}: {pull(lad, cc_g):+.2f} sigma; "
      f"Planck age as tau0 against them {pull(age_tau0, cc_g):+.2f} sigma")
intr = [(H_HMG, S_HMG), cc_app[:2], age_app]
w = np.array([1 / s ** 2 for _, s in intr])
mean = (np.sum(w * np.array([h for h, _ in intr])) / w.sum(), 1 / np.sqrt(w.sum()))
chi_int = sum(((h - mean[0]) / s) ** 2 for h, s in intr)
print(f"  H2 apparent-shape probes (two of them from the Planck data): CMB {H_HMG:.2f} +- {S_HMG:.2f}, chronometers "
      f"{cc_app[0]:.2f} +- {cc_app[1]:.2f}, Planck age as apparent age {age_app[0]:.2f} +- {age_app[1]:.2f}; "
      f"mutual chi2 {chi_int:.2f} (2 dof), mean {mean[0]:.2f} +- {mean[1]:.2f}; ladder {pull(lad, mean):+.2f} sigma")

assert abs(F_T - 0.9585) < 5e-5
assert abs(pull(lad, age_tau0) - 2.08) < 0.05 and abs(pull(lad, mean) - 4.7) < 0.3
assert round(cc_app[0], 2) == 68.74 and round(cc_g[0], 2) == 62.73
print("ok")
