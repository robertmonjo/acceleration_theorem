"""Which way the CMB age moves when the clocks of the plasma change, with distances held fixed.

The acoustic angle is theta* = r*/D_M with r* = int_{z*}^inf c_s dz/H_clk: the sound horizon counts the time of the
plasma clocks, D_M(z*) only the projected radius. A flat LCDM fitted to theta* with the same omega_b and omega_c returns
an H0 and an age; the reading "age as tau0" (D1) needs age_LCDM = tau0.

Proxy for the projected history: flat LCDM with the h of Planck 2018, so tau0 = 1/H0. z* is held at the Planck 2018
value (no recombination code), so the numbers give the direction and the size of the effect, not the fit.

Cases:
  clocks of g above z_c   H_clk = (1+z)/tau0 for z <= z_c and the projected H scaled continuously above z_c
  plasma clocks x k       H_clk = k H_proj for all z > z*

Values (constants.py): omega_b, omega_c, h and z* of Planck 2018 (Planck Collaboration 2020, A&A 641, A6);
omega_gamma from T_CMB (Fixsen 2009, ApJ 707, 916); N_eff = 3.046.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from constants import C_KM_S, H0_PLANCK, OMBH2_PLANCK, OMCH2_PLANCK, OMEGA_GAMMA_H2, OMEGA_R_H2, Z_STAR_PLANCK

C = C_KM_S
OB, OC = OMBH2_PLANCK, OMCH2_PLANCK
OG = OMEGA_GAMMA_H2
ORAD = OMEGA_R_H2
ZS = Z_STAR_PLANCK
H_BASE = H0_PLANCK / 100
H0 = 100*H_BASE
TAU0 = 1/H0


def E(z, h):
    om, orr = (OB + OC)/h**2, ORAD/h**2
    return np.sqrt(om*(1 + z)**3 + orr*(1 + z)**4 + 1 - om - orr)


def c_s(z):
    return C/np.sqrt(3*(1 + 3*OB/(4*OG)/(1 + z)))


def r_star(H, z_split=None):
    pieces = [(ZS, np.inf)] if z_split is None or z_split <= ZS else [(ZS, z_split), (z_split, np.inf)]
    return sum(quad(lambda z: c_s(z)/H(z), a, b, limit=400)[0] for a, b in pieces)


def d_m(h):
    return quad(lambda z: C/(100*h*E(z, h)), 0, ZS, limit=400)[0]


def age(h):
    return quad(lambda z: 1/((1 + z)*100*h*E(z, h)), 0, np.inf, limit=400)[0]


def lcdm_from_theta(theta):
    """Flat LCDM with the same omega_b, omega_c and acoustic angle theta: (H0 tau0, age/tau0), or None."""
    f = lambda h: r_star(lambda z: 100*h*E(z, h))/d_m(h) - theta
    if f(0.3)*f(1.5) > 0:
        return None
    h = brentq(f, 0.3, 1.5)
    return 100*h*TAU0, age(h)/TAU0


H_proj = lambda z: H0*E(z, H_BASE)
DM = d_m(H_BASE)
theta_base = r_star(H_proj)/DM
print(f"projected proxy: r* = {r_star(H_proj):.2f} Mpc, 100 theta* = {100*theta_base:.4f}, age/tau0 = {age(H_BASE)/TAU0:.4f}")

print("\nclocks of g up to z_c, projected H scaled continuously above z_c")
for zc in (10, 100, 1000, 1e4, 1e5, 1e6):
    f = (1 + zc)/(TAU0*H_proj(zc))
    H_clk = lambda z, zc=zc, f=f: (1 + z)/TAU0 if z <= zc else f*H_proj(z)
    ratio = r_star(H_clk, zc)/DM/theta_base
    fit = lcdm_from_theta(ratio*theta_base)
    s = "no flat LCDM with h in [0.3, 1.5]" if fit is None else f"LCDM H0 tau0 = {fit[0]:.3f}, age/tau0 = {fit[1]:.3f}"
    print(f"  z_c = {zc:7.0e}: H_clk/H_proj above z_c = {f:.4f}, theta*/theta*_proj = {ratio:7.3f}; {s}")
    assert ratio > 1.8 and fit is None

print("\nplasma clocks k times faster than the projected ones")
ages = {}
for k in (0.98, 1.0, 1.01, 1.02, 1.03):
    ratio = r_star(lambda z: k*H_proj(z))/DM/theta_base
    ht, ag = lcdm_from_theta(ratio*theta_base)
    ages[k] = ag
    print(f"  k = {k:.2f}: theta*/theta*_proj = {ratio:.4f}, LCDM H0 tau0 = {ht:.3f}, age/tau0 = {ag:.3f}")
assert all(ages[a] < ages[b] for a, b in zip(sorted(ages), sorted(ages)[1:]))
k1 = brentq(lambda k: lcdm_from_theta(r_star(lambda z: k*H_proj(z))/DM)[1] - 1, 1.0, 1.05)
print(f"age_LCDM = tau0 needs plasma clocks {100*(k1 - 1):.1f} % faster than the projected ones")
assert 1.01 < k1 < 1.03
print("ok")
