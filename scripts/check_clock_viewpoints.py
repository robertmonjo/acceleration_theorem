"""The chronometers read with the clocks of g or with the apparent Hubble function, and the joint tension of the
distance ladder, the chronometers, the Planck numbers and the oldest globular clusters under each reading.

Data: data/cc_chronometers.csv and data/cc_covariance.csv (sources in check_chronometers.py).

External values:
  distance ladder   H0 = 73.04 +- 1.04 km/s/Mpc                           Riess et al. 2022, ApJL 934, L7
  Planck 2018       H0 = 67.36 +- 0.54 km/s/Mpc, age = 13.797 +- 0.023 Gyr  Planck Collaboration 2020, A&A 641, A6
  hyperconical CMB  H_HMG(0) = 67.80 +- 0.34 km/s/Mpc, profile of the x0HMG fit to Planck TT over the fixed H_HMG(0)
                    (cmb_hyperconical, h0_profile.py, release code unchanged; minimum and Delta chi2 = 1 interpolated)
  globular clusters age = 13.32 +- 0.25 Gyr (statistical and systematic in quadrature)
                                                                          Valcin et al. 2021, JCAP 08, 017
Theorem: one local H0 = 1/tau0 for clocks and distances (g00(0) = 1, F'(0) = 1). The apparent Hubble function
osculates the flat LCDM with Omega_m = 2(1 + q_app)/3 = 0.3063, q_app = -0.540532, whose age is F_t/H0 with
F_t = 2/(3 sqrt(Omega_L)) asinh(sqrt(Omega_L/Omega_m)) = 0.9585.

Clock readings:
  clocks of g          H = (1+z)/tau0, the age of the clocks is tau0 (Assumption ass:comoving-clocks)
  apparent clocks      H = H_app(z), here the osculating flat LCDM; the age of the clocks is F_t tau0
Planck readings:
  intrinsic CMB        1/tau0 = H0_Planck
  age as tau0          1/tau0 = 1/age_Planck
  age as apparent age  1/tau0 = F_t/age_Planck
  hyperconical CMB     1/tau0 = H_HMG(0) of the hyperconical CMB fit
Ladder readings:
  ladder = 1/tau0      the slope of the distance at z -> 0, H_app(0) = 1/tau0 (F'(0) = 1)
  ladder = 1/t_app     the ladder reads 1/(F_t tau0), so that 1/tau0 = 73.04 F_t
Each combination fits one tau0 to the ladder, the chronometers (GLS with the full covariance, the shape fixed by the
clock reading) and the Planck value it implies; the globular clusters enter as a lower bound on the age of the
clocks, a pull (age - t_GC)/sigma counted only when negative. Q is the sum of the squared pulls, a consistency
statistic of the H0 values. The chronometer chi2 is linear in H0 for a fixed shape, chi2_CC(H0) = chi2_CC,min +
((H0 - h)/s)^2, so the full chi2 of ladder, the 38 chronometers, Planck and the bound is Q + chi2_CC,min; shapes are
compared with the full chi2.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from constants import (AGE_GC, AGE_PLANCK, H0_HMG_CMB, H0_LADDER, H0_PLANCK, KM_S_MPC_PER_INV_GYR, OM_APP,
                       Q_APP, SIG_AGE_GC, SIG_AGE_PLANCK, SIG_H0_HMG_CMB, SIG_H0_LADDER, SIG_H0_PLANCK,
                       T0_APP)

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
T_GC, S_GC = AGE_GC, SIG_AGE_GC
H_HMG, S_HMG = H0_HMG_CMB, SIG_H0_HMG_CMB
OM = OM_APP
OL = 1 - OM
F_T = T0_APP
assert round(OM, 4) == 0.3063 and round(F_T, 4) == 0.9585

SHAPES = {"clocks of g": (1 + z, 1.0), "apparent clocks": (np.sqrt(OM*(1 + z)**3 + OL), F_T)}


def gls(E):
    a = E @ Ci @ E
    h = (E @ Ci @ H)/a
    r = H - h*E
    return float(h), float(1/np.sqrt(a)), float(r @ Ci @ r)


fits = {}
for name, (E, ft) in SHAPES.items():
    h, s, c2 = gls(E)
    c2_lad = float((H - LADDER*E) @ Ci @ (H - LADDER*E))
    fits[name] = (h, s, c2, ft)
    print(f"{name:16s} H0 = {h:.2f} +- {s:.2f}, chi2 = {c2:.2f}; with H0 = {LADDER} fixed chi2 = {c2_lad:.2f};"
          f" ladder at {(LADDER - h)/np.hypot(S_LADDER, s):.2f} sigma")
assert round(fits["clocks of g"][0], 1) == 62.7 and round(fits["apparent clocks"][0], 1) == 68.7

LADDERS = {
    "ladder = 1/tau0": lambda ft: (LADDER, S_LADDER),
    "ladder = 1/t_app": lambda ft: (F_T*LADDER, F_T*S_LADDER),
}

PLANCK = {
    "intrinsic CMB": lambda ft: (H_PLANCK, S_PLANCK),
    "age as tau0": lambda ft: (GYR/AGE, GYR*S_AGE/AGE**2),
    "age as apparent age": lambda ft: (F_T*GYR/AGE, F_T*GYR*S_AGE/AGE**2),
    "hyperconical CMB": lambda ft: (H_HMG, S_HMG),
}

print("\none tau0 for ladder, chronometers, Planck and globular clusters (pulls in sigma)")
table = {}
for lname, lmap in LADDERS.items():
    hl, sl = lmap(F_T)
    for cname, (h, s, c2cc, ft) in fits.items():
        for pname, pmap in PLANCK.items():
            hp, sp = pmap(ft)

            def chi2(x):
                age = ft*GYR/x
                gc = min(0.0, (age - T_GC)/S_GC)
                return ((x - hl)/sl)**2 + ((x - h)/s)**2 + ((x - hp)/sp)**2 + gc**2

            x = minimize_scalar(chi2, bounds=(50, 90), method="bounded", options={"xatol": 1e-9}).x
            age = ft*GYR/x
            table[(lname, cname, pname)] = chi2(x)
            print(f"  {lname:16s} {cname:16s} {pname:20s} 1/tau0 = {x:6.2f}  Q = {chi2(x):6.2f}"
                  f"  full chi2 = {chi2(x) + c2cc:6.2f}"
                  f"  ladder {(hl - x)/sl:+.2f}  CC {(h - x)/s:+.2f}  Planck {(hp - x)/sp:+.2f}"
                  f"  clock age {age:.2f} Gyr, GC {(age - T_GC)/S_GC:+.2f}")

best = {l: min((k for k in table if k[0] == l), key=table.get) for l in LADDERS}
assert all(best[l][1:] == ("apparent clocks", "age as tau0") for l in LADDERS)
assert table[("ladder = 1/tau0", "clocks of g", "age as tau0")] - table[best["ladder = 1/tau0"]] > 10
assert round(table[best["ladder = 1/tau0"]], 1) == 5.2
full = {c: table[("ladder = 1/tau0", c, "hyperconical CMB")] + fits[c][2] for c in fits}
print(f"hyperconical CMB, full chi2: clocks of g {full['clocks of g']:.2f}, apparent clocks {full['apparent clocks']:.2f},"
      f" difference {full['clocks of g'] - full['apparent clocks']:.2f}")
assert round(full["clocks of g"] - full["apparent clocks"], 1) == 7.6
print("ok")
