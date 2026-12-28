"""What each way out of the chronometer test costs.

The clocks of g', the continuation of the identification along the comoving lines (Proposition prop:extension with
A = 1), give the chronometers H = (1+z)/tau0, forced by the homothety, the universality of clock rates and
synchronous formation (check_homothetic_clocks.py), 4.0 sigma from the ladder (check_chronometers.py). The theorem
now assumes route 4 (Assumption ass:comoving-clocks). The apparent reading H_app removes it (check_clock_viewpoints.py). Each hypothesis that can
be dropped, and what dropping it needs:
  1. regularity at the observer, F'(0) = 1: a distance slope 1/(lambda tau0) different from the clock slope 1/tau0
     needs lambda = H0_CC/H0_ladder, a conical point of total solid angle 4 pi lambda^2 in g' (local flatness lost);
  2. synchronous formation: a formation time tau_f(z) that makes d(tau - tau_f)/dz = -1/((1+z) H_app); its drift
     against the 1 per cent change of H that Moresco et al. 2022 (Living Rev. Relativ. 25, 6, sec. 3.1.4) estimate
     for a conservative drift;
  3. universality (stellar ages run with A(tau) relative to the clocks that define the redshift): the present
     fractional drift d ln A/dt = q_app/tau0 between the two kinds of clock;
  4. homothety (a lapse A(tau), the same for every clock): the extension of the identification off the past cone
     along the constant-tau slices instead of along the comoving lines. On the past cone of g, chi = ln(tau0/tau), so
     a function of the cone angle and a function of tau/tau0 coincide there: distances and redshifts cannot tell the
     two extensions apart; only readings along worldlines (ages) can. The comparison below is made on the cone of g;
on the cone of g_A a source of given redshift lies at another chi, and only functions of z are compared. check_integrated_time.py and
     check_split_lapse.py give the rest (D_app reproduced, d ln A/d ln tau = q_app, chronometers 68.7).
H_app: the flat LCDM that osculates the theorem (q_app = -0.540532); 1/tau0 = 68 km/s/Mpc for the units.
"""
import csv
from pathlib import Path
from constants import H0_LADDER, KM_S_MPC_PER_INV_GYR, OM_APP, Q_APP

import numpy as np
from scipy.integrate import quad, solve_ivp

GYR = KM_S_MPC_PER_INV_GYR
H0_UNIT = 68.0                                  # 1/tau0 in km/s/Mpc, for the units only
TAU0 = GYR / H0_UNIT
OM = OM_APP

# H0 of the chronometers read with the clocks of g, H = H0 (1+z): the GLS fit of check_chronometers.py
ROOT = Path(__file__).resolve().parents[1]
rows = list(csv.DictReader(open(ROOT / "data" / "cc_chronometers.csv", encoding="utf-8")))
f_cc = 1 + np.array([float(r["z"]) for r in rows])
H_cc = np.array([float(r["H"]) for r in rows])
Ci_cc = np.linalg.inv(np.loadtxt(ROOT / "data" / "cc_covariance.csv", delimiter=","))
H0_CC = float((f_cc @ Ci_cc @ H_cc) / (f_cc @ Ci_cc @ f_cc))
assert round(H0_CC, 2) == 62.73
OL = 1 - OM


def E(z):
    return np.sqrt(OM * (1 + z) ** 3 + OL)


def A_app(z):
    return (1 + z) / E(z)


# 1. regularity
lam = H0_CC / H0_LADDER
print(f"1. F'(0) = lambda = {lam:.3f}: solid angle 4 pi x {lam ** 2:.3f} at the observer of g' "
      f"(deficit {100 * (1 - lam ** 2):.0f} per cent); local flatness lost")

# 2. synchronous formation
print("2. formation-time drift that makes the chronometers read H_app:")
drift = {}
for z in (0.5, 1.0, 1.5, 2.0):
    dtf = TAU0 * ((1 / (1 + z) - 1) + quad(lambda x: A_app(x) / (1 + x) ** 2, 0, z)[0])
    age_g = TAU0 * z / (1 + z)
    drift[z] = dtf
    print(f"   z = {z}: tau_f(z) - tau_f(0) = {dtf:+.2f} Gyr (lookback time in g {age_g:.2f} Gyr); "
          f"H changes by {100 * (E(z) / (1 + z) - 1):+.1f} per cent against about 1 per cent (Moresco 2022)")

# 3. universality
rate = Q_APP / TAU0
print(f"3. present drift between stellar and spectral clocks: d ln A/dt = q_app/tau0 = {rate:.4f} per Gyr "
      f"= {rate * 1e-9:.2e} per yr; {100 * (A_app(1.0) - 1):+.1f} per cent of rate between z = 1 and today")

# 4. the two extensions coincide on the past cone
tau = np.linspace(0.3, 1.0, 50) * TAU0
sol = solve_ivp(lambda t, c: [-1 / t], (TAU0, tau[0]), [0.0], t_eval=tau[::-1], rtol=1e-12, atol=1e-14)
chi_cone = sol.y[0][::-1]
dev = np.max(np.abs(chi_cone - np.log(TAU0 / tau)))
f_angle = A_app(np.expm1(chi_cone))          # function of the cone angle chi
f_epoch = A_app(TAU0 / tau - 1)              # function of tau/tau0
print(f"4. past cone of g: max |chi - ln(tau0/tau)| = {dev:.1e}; max |A(chi) - A(tau/tau0)| on the cone = "
      f"{np.max(np.abs(f_angle - f_epoch)):.1e}")

assert abs(lam - 0.859) < 1e-3
assert drift[1.0] > 0.5 and all(abs(100 * (E(z) / (1 + z) - 1)) > 5 for z in (0.5, 1.0))
assert abs(rate - Q_APP * H0_UNIT / GYR) < 1e-12
assert dev < 1e-9 and np.max(np.abs(f_angle - f_epoch)) < 1e-9
print("ok")
