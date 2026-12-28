"""Cosmic chronometers against the apparent Hubble function H_app that the comoving clocks read under the
continuation of the identification along the constant-tau slices (Assumption ass:comoving-clocks, Proposition
prop:extension).

The theorem fixes H_app through order z^2 at the observer; the shape used here is the flat comparator without
radiation that osculates it, Omega_m = 2(1 + q_app)/3 with q_app = -2/9 - 1/pi (power class, k = 1, Table tab:varrho),
so the fit has one parameter, H0 = 1/tau0, as the coasting fit of check_chronometers.py.

Data and covariance as in check_chronometers.py. Reproduces the numbers of the chronometer paragraph of the theorem
that depend on the apparent reading: the joint fit and its distance to the distance ladder (Riess et al. 2022,
73.04 +- 1.04), the three subsets, the weight of Simon 2005, the effect of dropping the correlations (diag(C)) and
also the systematic terms (diag(sigma_H^2)), each with its range of distances, the distance to the hyperconical CMB value
(H_HMG(0) = 67.80 +- 0.34, check_clock_viewpoints.py), and the comparison with the age of the oldest globular clusters
(Valcin et al. 2021, 13.32 +- 0.25 Gyr) for formation redshifts 11 <= z_f <= 30 (Cimatti and Moresco 2023): the clock
age since z_f is tau0 (F_t - T(z_f)), with F_t = int_0^inf dz/((1+z)E) and T(z_f) = int_{z_f}^inf dz/((1+z)E).
The fit is linear in H0 for the fixed shape, so every value is exact (GLS). The numbers that do not depend on the shape
(the straight line through the Loubser 2025b points, the fractional errors of Simon 2005) and the two LCDM comparison
fits are reproduced by check_chronometers.py. The ages assume E(z) extended to every redshift. The counts and
correlations the paragraph quotes are asserted at the end: 37 degrees of freedom, the eight points of Simon 2005,
the Loubser 2025b correlations between 0.78 and 0.93, and Delta chi2 = 0.2 against the fit with Omega_m = 0.3153.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from constants import (AGE_GC, H0_HMG_CMB, H0_LADDER, KM_S_MPC_PER_INV_GYR, OM_APP, OM_PLANCK, Q_APP,
                       SIG_AGE_GC, SIG_H0_HMG_CMB, SIG_H0_LADDER, Z_FORMATION_GC)

DATA = Path(__file__).resolve().parents[1] / "data"
rows = list(csv.DictReader(open(DATA / "cc_chronometers.csv", encoding="utf-8")))
z = np.array([float(r["z"]) for r in rows])
H = np.array([float(r["H"]) for r in rows])
s_H = np.array([float(r["sigma_H"]) for r in rows])
ref = np.array([r["reference_key"] for r in rows])
C = np.loadtxt(DATA / "cc_covariance.csv", delimiter=",")
assert len(z) == 38 and C.shape == (38, 38)

GYR = KM_S_MPC_PER_INV_GYR
LADDER, S_LADDER = H0_LADDER, SIG_H0_LADDER
CMB, S_CMB = H0_HMG_CMB, SIG_H0_HMG_CMB
OM = OM_APP
assert abs(Q_APP + 0.540532) < 1e-6 and abs(OM - 0.306312) < 1e-6


def E(x):
    return np.sqrt(OM*(1 + x)**3 + 1 - OM)


def gls(m, Cm, shape):
    Ci = np.linalg.inv(Cm)
    f = shape[m]
    h = (f @ Ci @ H[m])/(f @ Ci @ f)
    r = H[m] - h*f
    return float(h), float(1/np.sqrt(f @ Ci @ f)), float(r @ Ci @ r)


def sub(m):
    return C[np.ix_(m, m)]


shape = E(z)
subsets = {
    "all": np.ones(len(z), bool),
    "no Loubser": ~np.isin(ref, ["Loubser2025a", "Loubser2025b"]),
    "no Simon, no Loubser": ~np.isin(ref, ["Simon2005", "Loubser2025a", "Loubser2025b"]),
    "Moresco only": np.isin(ref, ["Moresco2012", "Moresco2015", "Moresco2016"]),
}
res = {}
for name, m in subsets.items():
    h, sg, c2 = gls(m, sub(m), shape)
    d = (LADDER - h)/np.hypot(sg, S_LADDER)
    dc = (h - CMB)/np.hypot(sg, S_CMB)
    res[name] = (int(m.sum()), h, sg, c2, d, dc)
    print(f"{name:22s} N={m.sum():2d}  H0 = {h:6.2f} +- {sg:4.2f}  chi2 = {c2:5.2f}  "
          f"{d:.2f} sigma below the ladder, {dc:+.2f} sigma from the hyperconical CMB")

N, h, sg, c2, d, dc = res["all"]
coast = gls(subsets["all"], C, 1 + z)
print(f"coasting reading for comparison: H0 = {coast[0]:.2f} +- {coast[1]:.2f}, chi2 = {coast[2]:.2f}; "
      f"apparent reading lowers chi2 by {coast[2] - c2:.2f}")

# without the correlations (diag C), and without the systematic terms as well (diag sigma_H^2)
shift, narrow, dist = 0.0, 0.0, {"diagC": [], "diagS": []}
for name, m in subsets.items():
    h0, s0, _ = gls(m, sub(m), shape)
    for lab, Cm in (("diagC", np.diag(np.diag(sub(m)))), ("diagS", np.diag(s_H[m]**2))):
        h1, s1, _ = gls(m, Cm, shape)
        if lab == "diagC":
            shift = max(shift, abs(h1 - h0))
        else:
            narrow = max(narrow, s0/s1)
        dist[lab].append((LADDER - h1)/np.hypot(s1, S_LADDER))
print(f"without correlations: largest shift {shift:.2f}, distances {min(dist['diagC']):.2f} to {max(dist['diagC']):.2f}; "
      f"without systematics too: largest narrowing factor {narrow:.2f}, distances {min(dist['diagS']):.2f} to "
      f"{max(dist['diagS']):.2f}")

# weight of each source in the joint fit
Ci = np.linalg.inv(C)
w = (Ci @ shape)*shape/(shape @ Ci @ shape)
weights = {r: float(w[ref == r].sum()) for r in sorted(set(ref))}
print("weights:", {k: round(v, 3) for k, v in weights.items()})

# ages: the clocks read the apparent history, age today F_t tau0, age since z_f tau0 (F_t - T(z_f))
F_T = quad(lambda x: 1/((1 + x)*E(x)), 0, np.inf, epsabs=1e-13, epsrel=1e-12)[0]
F_T_exact = 2/(3*np.sqrt(1 - OM))*np.arcsinh(np.sqrt((1 - OM)/OM))
T = {zf: quad(lambda x: 1/((1 + x)*E(x)), zf, np.inf, epsabs=1e-14, epsrel=1e-12)[0] for zf in Z_FORMATION_GC}
t_gc, s_gc = AGE_GC, SIG_AGE_GC
H_age = {zf: GYR*(F_T - T[zf])/t_gc for zf in Z_FORMATION_GC}
sH = {zf: v*s_gc/t_gc for zf, v in H_age.items()}
H_bound = GYR*F_T/t_gc
sH_bound = H_bound*s_gc/t_gc
print(f"F_t = {F_T:.5f} (analytic {F_T_exact:.5f}); clock age at H0 = {h:.2f}: {GYR*F_T/h:.2f} +- "
      f"{GYR*F_T*sg/h**2:.2f} Gyr; at the ladder {GYR*F_T/LADDER:.2f} Gyr")
print(f"stellar ages: H0 < {H_bound:.2f} +- {sH_bound:.2f}; H0 from {H_age[11]:.2f} +- {sH[11]:.2f} (z_f = 11) "
      f"to {H_age[30]:.2f} +- {sH[30]:.2f} (z_f = 30)")
d_cc = (h - H_age[30])/np.hypot(sg, sH[30]) if h > H_age[30] else (H_age[11] - h)/np.hypot(sg, sH[11])
d_lad = (LADDER - H_age[30])/np.hypot(S_LADDER, sH[30])
in_range = H_age[11] <= h <= H_age[30]
print(f"chronometers {'inside' if in_range else 'outside'} the age range; ladder {d_lad:.2f} sigma above it, "
      f"clock age at the ladder {GYR*F_T/LADDER - t_gc:+.2f} Gyr from the clusters")

assert N == 38 and round(h, 2) == 68.74 and round(sg, 2) == 2.56 and round(c2, 2) == 23.77
assert round(d, 2) == 1.55 and abs(dc) < 0.5
assert abs(F_T - F_T_exact) < 1e-9 and round(F_T, 4) == 0.9585
assert res["no Loubser"][0] == 34 and res["no Simon, no Loubser"][0] == 26 and res["Moresco only"][0] == 15
assert all(r[4] < 2.0 for r in res.values())
assert [round(res[k][4], 1) for k in ("no Loubser", "no Simon, no Loubser", "Moresco only")] == [1.1, 1.3, 0.8]
assert round(weights["Simon2005"], 2) == 0.66 and round(shift, 1) == 2.1 and round(narrow) == 4
assert [round(min(dist["diagC"]), 1), round(max(dist["diagC"]), 1)] == [1.3, 1.6]
assert [round(min(dist["diagS"]), 1), round(max(dist["diagS"]), 1)] == [2.3, 2.5]
assert min(dist["diagC"]) < d  # dropping the correlations does not raise every distance
assert round(H_bound, 1) == 70.4 and round(sH_bound, 1) == 1.3
assert round(H_age[11], 1) == 68.2 and round(H_age[30], 1) == 69.8 and round(sH[11], 1) == 1.3 and round(sH[30], 1) == 1.3
assert in_range and round(d_lad, 1) == 1.9 and round(GYR*F_T/h, 1) == 13.6 and round(GYR*F_T*sg/h**2, 1) == 0.5
# counts and correlations quoted in the chronometer paragraph
m_lb = ref == "Loubser2025b"
sd = np.sqrt(np.diag(C))
R_lb = (C/np.outer(sd, sd))[np.ix_(m_lb, m_lb)]
corr_lb = sorted(R_lb[np.triu_indices(int(m_lb.sum()), 1)])
dof = N - 1
# Omega_m = 0.315 of the paragraph is the Planck 2018 value OM_PLANCK rounded to three decimals
OM_R = round(OM_PLANCK, 3)
h315, _, c2_315 = gls(subsets["all"], C, np.sqrt(OM_PLANCK*(1 + z)**3 + 1 - OM_PLANCK))
c2_315r = gls(subsets["all"], C, np.sqrt(OM_R*(1 + z)**3 + 1 - OM_R))[2]
print(f"dof = {dof}; Simon 2005 points: {int((ref == 'Simon2005').sum())}; Loubser 2025b correlations "
      f"{', '.join(f'{c:.3f}' for c in corr_lb)}; Omega_m = {OM_PLANCK}: H0 = {h315:.2f}, chi2 = {c2_315:.2f}, "
      f"Delta chi2 = {c2 - c2_315:.2f} ({c2 - c2_315r:.2f} with {OM_R} rounded)")
assert dof == 37 and int((ref == "Simon2005").sum()) == 8
assert len(corr_lb) == 3 and [round(c, 3) for c in corr_lb] == [0.776, 0.830, 0.932]
assert round(corr_lb[0], 2) == 0.78 and round(corr_lb[-1], 2) == 0.93
assert round(c2_315, 2) == 23.60 and round(c2 - c2_315, 2) == 0.17 and round(c2 - c2_315, 1) == 0.2
assert round(c2 - c2_315r, 1) == 0.2
assert round(GYR*F_T/LADDER, 2) == 12.83 and round(t_gc - GYR*F_T/LADDER, 2) == 0.49 and round(coast[2] - c2, 1) == 2.1
print("ok")
