"""Cosmic chronometers against the coasting Hubble function H = H0 (1+z) of the comoving clocks.

Data: data/cc_chronometers.csv (38 measurements, increasing z) and data/cc_covariance.csv, the covariance that adds
the initial-mass-function, stellar-library and population-synthesis terms common to the Moresco 2012/2015/2016 points
(Moresco et al. 2020) and the published correlations between the three points of Loubser et al. 2025b.

Reproduces every number of the chronometer paragraph of the theorem: the joint fit, its distance to the distance
ladder (Riess et al. 2022, 73.04 +- 1.04 km/s/Mpc), the weight of each source, the straight line through the three
correlated Loubser points, the three subsets, the effect of dropping the correlations, and the comparison with the
age of the oldest globular clusters (Valcin et al. 2021, 13.32 +- 0.10 (stat) +- 0.23 (sys) Gyr) for formation
redshifts 11 <= z_f <= 30 (Cimatti and Moresco 2023), and the spatially flat LCDM fit to the same data and covariance
(profile likelihood of H0 over Omega_m). The fit is linear in H0, so every value is exact (GLS).
"""
import csv
from pathlib import Path
import numpy as np
from constants import (AGE_GC, H0_LADDER, KM_S_MPC_PER_INV_GYR, OM_PLANCK, SIG_AGE_GC,
                       SIG_AGE_GC_CONSERVATIVE, SIG_H0_LADDER, Z_FORMATION_GC)

DATA = Path(__file__).resolve().parents[1] / "data"
rows = list(csv.DictReader(open(DATA / "cc_chronometers.csv", encoding="utf-8")))
z = np.array([float(r["z"]) for r in rows])
H = np.array([float(r["H"]) for r in rows])
s = np.array([float(r["sigma_H"]) for r in rows])
ref = np.array([r["reference_key"] for r in rows])
C = np.loadtxt(DATA / "cc_covariance.csv", delimiter=",")
assert len(z) == 38 and C.shape == (38, 38) and np.all(np.diff(z) >= 0)

GYR = KM_S_MPC_PER_INV_GYR
LADDER, S_LADDER = H0_LADDER, SIG_H0_LADDER


def gls(m, Cm):
    """Coasting fit H0 (1+z) on the subset m with covariance Cm: H0, its error, chi2."""
    Ci = np.linalg.inv(Cm)
    f = 1 + z[m]
    h = (f @ Ci @ H[m])/(f @ Ci @ f)
    r = H[m] - h*f
    return float(h), float(1/np.sqrt(f @ Ci @ f)), float(r @ Ci @ r)


def sub(m):
    return C[np.ix_(m, m)]


every = np.ones(len(z), bool)
subsets = {
    "all": every,
    "no Loubser": ~np.isin(ref, ["Loubser2025a", "Loubser2025b"]),
    "no Simon, no Loubser": ~np.isin(ref, ["Simon2005", "Loubser2025a", "Loubser2025b"]),
    "Moresco only": np.isin(ref, ["Moresco2012", "Moresco2015", "Moresco2016"]),
}
res = {}
for name, m in subsets.items():
    h, sg, c2 = gls(m, sub(m))
    d = (LADDER - h)/np.hypot(sg, S_LADDER)
    res[name] = (int(m.sum()), h, sg, c2, d)
    print(f"{name:22s} N={m.sum():2d}  H0 = {h:6.2f} +- {sg:4.2f}  chi2 = {c2:5.2f}  {d:.1f} sigma below the ladder")

# numbers quoted in the manuscript
N, h, sg, c2, d = res["all"]
assert N == 38 and round(h, 1) == 62.7 and round(sg, 1) == 2.3 and round(c2, 1) == 25.9 and round(d, 1) == 4.0
assert res["no Loubser"][0] == 34 and round(res["no Loubser"][4], 1) == 3.4
assert res["no Simon, no Loubser"][0] == 26 and round(res["no Simon, no Loubser"][4], 1) == 3.0
assert res["Moresco only"][0] == 15 and round(res["Moresco only"][4], 1) == 2.3

# weight of each source in the joint fit (the GLS weights of H0 summed per source; they add up to one)
Ci = np.linalg.inv(C)
f = 1 + z
w = (Ci @ f)*f/(f @ Ci @ f)
assert abs(w.sum() - 1) < 1e-12
weights = {r: float(w[ref == r].sum()) for r in sorted(set(ref))}
print("weights:", {k: round(v, 3) for k, v in weights.items()})
assert round(weights["Simon2005"], 2) == 0.64
rel = s[ref == "Simon2005"]/H[ref == "Simon2005"]
print(f"Simon2005 fractional errors: {rel.min():.3f} to {rel.max():.3f}")
assert round(100*rel.min()) == 10 and round(100*rel.max()) == 20  # "between 10% and 20%", to the percent

# the three correlated points of Loubser 2025b: a straight line through them
mL = ref == "Loubser2025b"
CL = np.linalg.inv(sub(mL))
A = np.vstack([np.ones(mL.sum()), z[mL]]).T
rL = H[mL] - A @ np.linalg.solve(A.T @ CL @ A, A.T @ CL @ H[mL])
chiL = float(rL @ CL @ rL)
corr = sub(mL)/np.sqrt(np.outer(np.diag(sub(mL)), np.diag(sub(mL))))
print(f"Loubser2025b: correlations {sorted(np.round(corr[np.triu_indices(3, 1)], 3))}, straight line chi2 = {chiL:.2f} (1 dof)")
assert round(chiL, 1) == 4.8 and 0.77 < corr[np.triu_indices(3, 1)].min() and corr.max() < 1.0001

# without the correlations: the central value moves by at most 3.8 and the error narrows by up to a factor four
shift, narrow = 0.0, 0.0
for name, m in subsets.items():
    h0, s0, _ = gls(m, sub(m))
    for Cm in (np.diag(np.diag(sub(m))), np.diag(s[m]**2)):
        h1, s1, _ = gls(m, Cm)
        shift, narrow = max(shift, abs(h1 - h0)), max(narrow, s0/s1)
        assert s1 < s0 and (LADDER - h1)/np.hypot(s1, S_LADDER) > (LADDER - h0)/np.hypot(s0, S_LADDER)
print(f"without correlations: largest shift {shift:.2f}, largest narrowing factor {narrow:.2f}")
assert round(shift, 1) <= 3.8 and round(narrow, 1) == 4.0

# model-independent ages: in g the proper time since redshift z_f is tau_0 z_f/(1+z_f)
t_gc, s_gc = AGE_GC, SIG_AGE_GC
H_age = {zf: GYR*zf/((1 + zf)*t_gc) for zf in Z_FORMATION_GC}
sH = {zf: v*s_gc/t_gc for zf, v in H_age.items()}
print(f"stellar ages: H0 from {H_age[11]:.2f} +- {sH[11]:.2f} (z_f = 11) to {H_age[30]:.2f} +- {sH[30]:.2f} (z_f = 30)")
assert round(s_gc, 2) == 0.25
s_gc_cons = SIG_AGE_GC_CONSERVATIVE  # the larger systematic of Valcin et al. 2021
H_bound, sH_bound = GYR/t_gc, GYR*s_gc/t_gc**2  # z_f -> infinity: tau_0 > t_GC
print(f"conservative age error {s_gc_cons:.2f} Gyr; age bound H0 < {H_bound:.2f} +- {sH_bound:.2f}")
assert round(s_gc_cons, 2) == 0.34 and round(H_bound, 1) == 73.4 and round(sH_bound, 1) == 1.4
assert round(H_age[11], 1) == 67.3 and round(H_age[30], 1) == 71.0 and round(sH[11], 1) == 1.3 and round(sH[30], 1) == 1.3
d_cc = (H_age[11] - h)/np.hypot(sg, sH[11])
d_lad = (LADDER - H_age[30])/np.hypot(S_LADDER, sH[30])
tau_cc, s_tau_cc, tau_lad = GYR/h, GYR*sg/h**2, GYR/LADDER
print(f"chronometers {d_cc:.1f} sigma below, tau_0 = {tau_cc:.2f} +- {s_tau_cc:.2f} Gyr; ladder {d_lad:.1f} sigma above,"
      f" tau_0 = {tau_lad:.2f} Gyr, {tau_lad - t_gc:.2f} Gyr after the clusters")
assert round(d_cc, 1) == 1.7 and round(tau_cc, 1) == 15.6 and round(s_tau_cc, 1) == 0.6
assert round(d_lad, 1) == 1.2 and round(tau_lad, 2) == 13.39 and round(tau_lad - t_gc, 2) == 0.07

# spatially flat LCDM, H0 sqrt(Om (1+z)^3 + 1 - Om), on the same data and covariance: profile likelihood of H0 over Om
# for fixed Om the fit is linear in H0: chi2 = chi2_min(Om) + A(Om) (H0 - h(Om))^2, exact in H0
Om = np.linspace(0.0, 1.0, 20001)
E = np.sqrt(Om[:, None]*(1 + z)**3 + 1 - Om[:, None])
A_om = np.einsum("ij,jk,ik->i", E, Ci, E)
h_om = (E @ Ci @ H)/A_om
R = H[None, :] - h_om[:, None]*E
c2_om = np.einsum("ij,jk,ik->i", R, Ci, R)
ib = c2_om.argmin()
h_l, c2_l, om_l = h_om[ib], c2_om[ib], Om[ib]
# Delta chi2 = 1 on the profile: the union over Om of h(Om) +- sqrt((chi2_min + 1 - chi2_min(Om))/A(Om))
ok_om = c2_om <= c2_l + 1
half = np.sqrt((c2_l + 1 - c2_om[ok_om])/A_om[ok_om])
lo, hi = h_l - (h_om[ok_om] - half).min(), (h_om[ok_om] + half).max() - h_l
d_l = (LADDER - h_l)/np.hypot(hi, S_LADDER)
print(f"flat LCDM: Om = {om_l:.3f}, H0 = {h_l:.2f} -{lo:.2f} +{hi:.2f}, chi2 = {c2_l:.2f} (36 dof),"
      f" {d_l:.1f} sigma below the ladder; coasting chi2 - LCDM chi2 = {c2 - c2_l:.2f}")
assert round(h_l, 1) == 66.3 and round(lo, 1) == 4.6 and round(hi, 1) == 4.5 and round(d_l, 1) == 1.4
assert round(c2_l, 1) == 23.4 and round(c2 - c2_l, 1) == 2.5 and round(om_l, 2) == 0.35

# one parameter with the LCDM shape: Om fixed at the Planck 2018 value (TT,TE,EE+lowE+lensing)
E1 = np.sqrt(OM_PLANCK*(1 + z)**3 + 1 - OM_PLANCK)
A1 = E1 @ Ci @ E1
h1, s1 = (E1 @ Ci @ H)/A1, 1/np.sqrt(A1)
r1 = H - h1*E1
c2_1, d_1 = float(r1 @ Ci @ r1), (LADDER - h1)/np.hypot(1/np.sqrt(A1), S_LADDER)
print(f"LCDM with Om = {OM_PLANCK}: H0 = {h1:.2f} +- {s1:.2f}, chi2 = {c2_1:.2f} (37 dof), {d_1:.2f} sigma below the ladder")
assert round(h1, 1) == 68.2 and round(s1, 1) == 2.5 and round(c2_1, 1) == 23.6 and round(d_1, 1) == 1.8
print("ok")
