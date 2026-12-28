"""Dependence of the distance-ladder H0 on the deceleration q0 and jerk j0 assumed for the Hubble-flow supernovae.

Ladder relations (Riess et al. 2022, ApJL 934, L7, hereafter R22; same form in Riess et al. 2016, ApJ 826, 56,
Eqs. 5 and 9):

    R22 Eq. (4):  a_B = log10{ c z [1 + (1 - q0) z/2 - (1 - q0 - 3 q0^2 + j0) z^2/6] } - 0.2 m_B^0
    R22 Eq. (5):  log10 H0 = 0.2 M_B^0 + a_B + 5

with z the Hubble-diagram redshift, m_B^0 the standardized peak magnitude and M_B^0 the fiducial luminosity calibrated
by the Cepheid hosts. R22 adopts q0 = -0.55 and j0 = 1 (the j0 of Riess et al. 2016, ApJ 826, 56) and obtains H0 = 73.04 +- 1.04 km/s/Mpc, M_B^0 = -19.253 and
a_B = 0.714158 (R22 Table 5, baseline). In R22 the Hubble-flow rows of the linear system read
y = m_B^0 - 5 log10(c z {...}) - 25 = M_B^0 - 5 log10 H0. R22 Eq. (4) is the third-order expansion of the luminosity
distance of a spatially flat model, H0 D_L / c = z [1 + (1 - q0) z/2 - (1 - q0 - 3 q0^2 + j0) z^2/6 + O(z^3)].
Replacing the bracket by another distance law D(z) = H0 D_L / c with M_B^0 fixed changes log10 H0 by the weighted
mean of log10[D(z)/D_ref(z)] over the Hubble-flow sample.

Distance laws compared:
    reference      Eq. (4), q0 = -0.55, j0 = 1
    q0 = -0.5405   Eq. (4), j0 = 1
    q0 = 0, j0 = 0 Eq. (4); third-order expansion of the flat coasting law
    Milne          D = z (1 + z/2), exact empty open model (Eq. (4) with q0 = 0, j0 = -1, all higher orders zero)
    flat coasting  D = (1 + z) ln(1 + z), exact
    q0 = +1        Eq. (4), j0 = 1

Weights:
    diag   inverse variance from m_b_corr_err_DIAG
    gls    generalized least squares with the STAT+SYS covariance restricted to the Hubble-flow rows
    joint  simultaneous fit of M_B^0 and 5 log10 H0 to the Cepheid-host supernovae (m_B^0 - CEPH_DIST = M_B^0) and
           the Hubble-flow supernovae with the STAT+SYS covariance of both sets, which carries the cross covariance
           between calibrators and Hubble flow and the Cepheid-host distance covariance

Data: Pantheon+SH0ES release (Scolnic et al. 2022; Brout et al. 2022),
    https://github.com/PantheonPlusSH0ES/DataRelease/tree/main/Pantheon%2B_Data/4_DISTANCES_AND_COVAR
    Pantheon+SH0ES.dat           columns used: CID, zHD (CMB frame, peculiar-velocity corrected), m_b_corr,
                                 m_b_corr_err_DIAG, CEPH_DIST, IS_CALIBRATOR, USED_IN_SH0ES_HF
    Pantheon+SH0ES_STAT+SYS.cov  first line N = 1701, then the N x N matrix read row by row
The Hubble-flow sample is USED_IN_SH0ES_HF = 1 (277 light curves at 0.0233 < zHD < 0.15 in late-type hosts, R22
Sect. 5). Optionally, the R22 linear system (y, L, C) is solved to recover the published H0 and a_B:
    https://github.com/PantheonPlusSH0ES/DataRelease/tree/main/SH0ES_Data
    ally_shoes_ceph_topantheonwt6.0_112221.fits, alll_..., allc_... (the last one is stored with Git LFS)

Usage:
    python check_ladder_cosmography.py DATA_DIR [--shoes-dir FITS_DIR]
"""
import argparse
from pathlib import Path
from constants import AB_LADDER, C_KM_S, H0_LADDER, J0_LADDER, MB_LADDER, Q0_LADDER, Q_APP, SIG_H0_LADDER

import numpy as np

C_KMS = C_KM_S
H0_R22, SIG_H0_R22 = H0_LADDER, SIG_H0_LADDER
MB_R22, AB_R22 = MB_LADDER, AB_LADDER
Q0_R22, J0_R22 = Q0_LADDER, J0_LADDER
LN10 = np.log(10.0)


def cosmographic(q0, j0):
    """H0 D_L / c of R22 Eq. (4) as a function of z."""
    return lambda z: z*(1 + (1 - q0)*z/2 - (1 - q0 - 3*q0**2 + j0)*z**2/6)


CASES = [
    ("reference q0=-0.55, j0=1", cosmographic(Q0_R22, J0_R22)),
    (f"q0={Q_APP:.4f}, j0=1", cosmographic(Q_APP, 1.0)),
    ("q0=0, j0=0 (third order of flat coasting)", cosmographic(0.0, 0.0)),
    ("Milne z(1+z/2), exact", lambda z: z*(1 + z/2)),
    ("flat coasting (1+z)ln(1+z), exact", lambda z: (1 + z)*np.log1p(z)),
    ("q0=+1, j0=1", cosmographic(1.0, 1.0)),
]


def read_table(path):
    lines = [l for l in open(path, encoding="ascii").read().splitlines() if l.strip()]
    header = lines[0].split()
    rows = [l.split() for l in lines[1:]]
    assert all(len(r) == len(header) for r in rows)
    return {h: [r[i] for r in rows] for i, h in enumerate(header)}


def read_cov(path):
    vals = np.array(open(path, encoding="ascii").read().split(), dtype=float)
    n = int(vals[0])
    assert vals.size == n*n + 1
    cov = vals[1:].reshape(n, n)
    assert np.abs(cov - cov.T).max() < 1e-6
    return 0.5*(cov + cov.T)


def gls(L, y, cov):
    ci = np.linalg.inv(cov)
    pcov = np.linalg.inv(L.T @ ci @ L)
    return pcov @ L.T @ ci @ y, pcov


def r22_system(fits_dir):
    """Solve the published R22 system: returns 5 log10 H0, its error and M_B^0."""
    from astropy.io import fits
    d = Path(fits_dir)
    y = fits.getdata(d / "ally_shoes_ceph_topantheonwt6.0_112221.fits").astype(float)
    L = fits.getdata(d / "alll_shoes_ceph_topantheonwt6.0_112221.fits").astype(float).T
    cov = fits.getdata(d / "allc_shoes_ceph_topantheonwt6.0_112221.fits").astype(float)
    q, pcov = gls(L, y, cov)
    hf = L[:, -1] != 0
    assert y.size == 3492 and L.shape[1] == 47 and hf.sum() == 277
    assert np.all(L[hf, -1] == -1) and np.all(L[hf, -5] == 1)
    return q[-1], np.sqrt(pcov[-1, -1]), q[-5]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir", help="directory with Pantheon+SH0ES.dat and Pantheon+SH0ES_STAT+SYS.cov")
    ap.add_argument("--shoes-dir", help="directory with the R22 y, L, C fits files")
    args = ap.parse_args()
    d = Path(args.data_dir)

    if args.shoes_dir:
        five_log_h0, err, mb = r22_system(args.shoes_dir)
        a_b = five_log_h0/5 - 0.2*mb - 5
        print(f"R22 system: 5 log10 H0 = {five_log_h0:.4f} +- {err:.4f}, H0 = {10**(five_log_h0/5):.2f}, "
              f"M_B = {mb:.3f}, a_B from R22 Eq. (5) = {a_b:.6f}")
        assert round(10**(five_log_h0/5), 2) == H0_R22 and round(mb, 3) == MB_R22 and abs(a_b - AB_R22) < 5e-6

    t = read_table(d / "Pantheon+SH0ES.dat")
    cov_all = read_cov(d / "Pantheon+SH0ES_STAT+SYS.cov")
    z_all = np.array(t["zHD"], float)
    m_all = np.array(t["m_b_corr"], float)
    e_all = np.array(t["m_b_corr_err_DIAG"], float)
    ceph = np.array(t["CEPH_DIST"], float)
    hf = np.array(t["USED_IN_SH0ES_HF"], int) == 1
    cal = np.array(t["IS_CALIBRATOR"], int) == 1
    assert cov_all.shape == (z_all.size, z_all.size) == (1701, 1701) and not np.any(hf & cal)

    z, m, e = z_all[hf], m_all[hf], e_all[hf]
    n_hf, n_sn = int(hf.sum()), len(set(np.array(t["CID"])[hf]))
    print(f"Hubble flow: {n_hf} light curves of {n_sn} SNe, zHD in [{z.min():.5f}, {z.max():.5f}], "
          f"mean {z.mean():.4f}, median {np.median(z):.4f}; calibrators: {int(cal.sum())}")
    assert n_hf == 277 and n_sn == 238 and int(cal.sum()) == 77
    assert 0.0233 < z.min() and z.max() < 0.15

    w_diag = 1/e**2
    w_diag /= w_diag.sum()
    ci = np.linalg.inv(cov_all[np.ix_(hf, hf)])
    w_gls = ci.sum(axis=1)
    w_gls /= w_gls.sum()
    for name, w in (("diag", w_diag), ("gls", w_gls)):
        print(f"weighted mean zHD ({name}) = {w @ z:.4f}")

    idx = np.concatenate([np.where(cal)[0], np.where(hf)[0]])
    ncal = int(cal.sum())
    cov_j = cov_all[np.ix_(idx, idx)]
    L_j = np.zeros((idx.size, 2))
    L_j[:, 0] = 1
    L_j[ncal:, 1] = -1
    cij = np.linalg.inv(cov_j)
    w_joint = -(np.linalg.inv(L_j.T @ cij @ L_j) @ L_j.T @ cij)[1, ncal:]
    assert abs(w_joint.sum() - 1) < 1e-9
    print(f"weighted mean zHD (joint) = {w_joint @ z:.4f}")

    def joint(dist):
        y = np.concatenate([m_all[cal] - ceph[cal], m - 5*np.log10(C_KMS*dist(z)) - 25])
        q, pcov = gls(L_j, y, cov_j)
        return q[0], q[1], np.sqrt(pcov[1, 1])

    ab_ref = {}
    res = {}
    print(f"\n{'case':44s} {'method':6s} {'a_B':>9s} {'dln H0':>9s} {'dH0':>7s} {'H0':>6s}")
    for label, dist in CASES:
        a = np.log10(C_KMS*dist(z)) - 0.2*m
        for name, w in (("diag", w_diag), ("gls", w_gls)):
            ab = w @ a
            ab_ref.setdefault(name, ab)
            dln = LN10*(ab - ab_ref[name])
            res[label, name] = (ab, dln, H0_R22*np.expm1(dln), H0_R22*np.exp(dln))
        mb, flh, sflh = joint(dist)
        ab = flh/5 - 0.2*mb - 5
        ab_ref.setdefault("joint", ab)
        res.setdefault(("ref", "joint"), (mb, flh, sflh))
        dln = LN10*(flh - res["ref", "joint"][1])/5
        res[label, "joint"] = (ab, dln, H0_R22*np.expm1(dln), H0_R22*np.exp(dln))
        for name in ("diag", "gls", "joint"):
            ab, dln, dh, h = res[label, name]
            print(f"{label:44s} {name:6s} {ab:9.6f} {dln:+9.5f} {dh:+7.3f} {h:6.2f}")

    mb0, flh0, sflh0 = res["ref", "joint"]
    print(f"\njoint ladder (Pantheon+ calibrators and Hubble flow only): M_B = {mb0:.4f}, "
          f"H0 = {10**(flh0/5):.2f} +- {LN10/5*10**(flh0/5)*sflh0:.2f}")

    # first-order sensitivities at the R22 point: d ln f / d q0, d ln f / d j0 for f = D / z
    f = 1 + (1 - Q0_R22)*z/2 - (1 - Q0_R22 - 3*Q0_R22**2 + J0_R22)*z**2/6
    dq = (-z/2 + (1 + 6*Q0_R22)*z**2/6)/f
    dj = (-z**2/6)/f
    sens = {name: (w @ dq, w @ dj) for name, w in (("diag", w_diag), ("gls", w_gls))}
    for name, (sq, sj) in sens.items():
        print(f"d ln H0/d q0 = {sq:+.5f}, d ln H0/d j0 = {sj:+.6f} ({name}); "
              f"dH0/dq0 = {H0_R22*sq:+.3f}, dH0/dj0 = {H0_R22*sj:+.4f} km/s/Mpc")

    # reported numbers
    assert round(z.mean(), 4) == 0.0536 and abs(np.median(z) - 0.03725) < 1e-9
    assert round(w_diag @ z, 4) == 0.0557 and round(w_gls @ z, 4) == 0.0610 and round(w_joint @ z, 4) == 0.0561
    assert round(ab_ref["diag"], 4) == 0.7152 and round(ab_ref["gls"], 4) == 0.7160 and round(ab_ref["joint"], 4) == 0.7159
    assert round(mb0, 3) == -19.247 and round(10**(flh0/5), 2) == 73.53
    expected_dh = {
        "diag": [0.0, -0.02, -1.03, -0.98, -1.03, -2.82],
        "gls": [0.0, -0.02, -1.12, -1.06, -1.11, -3.05],
        "joint": [0.0, -0.02, -1.03, -0.98, -1.03, -2.83],
    }
    for name, dhs in expected_dh.items():
        assert abs(res[CASES[0][0], name][1]) < 1e-12
        for (label, _), dh in zip(CASES, dhs):
            assert round(res[label, name][2], 2) == dh + 0.0, (label, name, res[label, name][2])
        # exact flat coasting against its own third-order expansion (q0 = 0, j0 = 0)
        assert abs(res[CASES[4][0], name][2] - res[CASES[2][0], name][2]) < 0.005
    assert round(sens["diag"][0], 4) == -0.0279 and round(sens["gls"][0], 4) == -0.0305
    assert round(sens["diag"][1], 5) == -0.00069 and round(sens["gls"][1], 5) == -0.00081


if __name__ == "__main__":
    main()
