"""Constants shared by the scripts: unit conversions, physical constants, values taken from the literature,
and the closed forms of the theorem at k = 1 and varrho = 1.

Every literature value carries its unit and its source. Derived quantities are computed here from their
definitions and are not typed by hand.
"""
import math

# ---------------------------------------------------------------------------------------------------------
# Exact definitions and unit conversions
# ---------------------------------------------------------------------------------------------------------
C_KM_S = 299792.458                         # speed of light, km/s (SI definition)
C_SI = 1e3 * C_KM_S                         # m/s
AU_KM = 149597870.7                         # astronomical unit, km (IAU 2012 Resolution B2)
PC_KM = AU_KM * 648000 / math.pi            # parsec, km (IAU 2015 Resolution B2)
MPC_KM = 1e6 * PC_KM                        # megaparsec, km
JULIAN_YEAR_S = 365.25 * 86400              # Julian year, s
GYR_S = 1e9 * JULIAN_YEAR_S                 # gigayear, s
KM_S_MPC_PER_INV_GYR = MPC_KM / GYR_S       # 1/Gyr expressed in km/s/Mpc (977.79...)

K_B_SI = 1.380649e-23                       # Boltzmann constant, J/K (SI definition)
H_PLANCK_SI = 6.62607015e-34                # Planck constant, J s (SI definition)
HBAR_SI = H_PLANCK_SI / (2 * math.pi)
G_SI = 6.67430e-11                          # Newton constant, m^3 kg^-1 s^-2 (CODATA 2018)

# ---------------------------------------------------------------------------------------------------------
# Radiation content
# ---------------------------------------------------------------------------------------------------------
T_CMB_K = 2.72548                           # CMB temperature, K (Fixsen 2009, ApJ 707, 916, abstract)
N_EFF = 3.046                               # effective number of neutrino species (Mangano et al. 2005,
                                            # Nucl. Phys. B 729, 221; baseline of Planck 2018)
NU_PER_SPECIES = 7 / 8 * (4 / 11) ** (4 / 3)          # neutrino to photon density ratio per species


def _omega_gamma_h2():
    """Photon density parameter times h^2: black-body density at T_CMB over the critical density at h = 1."""
    u = math.pi ** 2 / 15 * (K_B_SI * T_CMB_K) ** 4 / (HBAR_SI * C_SI) ** 3      # J/m^3
    h100 = 100.0 / MPC_KM                                                        # 100 km/s/Mpc in 1/s
    rho_crit = 3 * h100 ** 2 / (8 * math.pi * G_SI)                              # kg/m^3
    return u / C_SI ** 2 / rho_crit


OMEGA_GAMMA_H2 = _omega_gamma_h2()                                   # 2.4729e-5
OMEGA_R_H2 = OMEGA_GAMMA_H2 * (1 + NU_PER_SPECIES * N_EFF)           # photons and massless neutrinos

# ---------------------------------------------------------------------------------------------------------
# Distance ladder
# ---------------------------------------------------------------------------------------------------------
# Riess et al. 2022, ApJL 934, L7: H0 in km/s/Mpc with systematics (abstract), M_B^0 in mag and a_B of the
# baseline fit (Table 5), and the deceleration q0 adopted there (Sect. 5.2); the jerk j0 = 1 adopted with it is
# that of Riess et al. 2016, ApJ 826, 56
H0_LADDER, SIG_H0_LADDER = 73.04, 1.04
MB_LADDER, AB_LADDER = -19.253, 0.714158
Q0_LADDER, J0_LADDER = -0.55, 1.0
Z_HF_LADDER = (0.0233, 0.15)                         # redshift window of the Hubble-flow sample (Sect. 6.7)

# ---------------------------------------------------------------------------------------------------------
# Planck 2018 (Planck Collaboration 2020, A&A 641, A6), Table 2, TT,TE,EE+lowE+lensing
# ---------------------------------------------------------------------------------------------------------
H0_PLANCK, SIG_H0_PLANCK = 67.36, 0.54               # km/s/Mpc
OM_PLANCK, SIG_OM_PLANCK = 0.3153, 0.0073            # Omega_m
OMH2_PLANCK, SIG_OMH2_PLANCK = 0.1430, 0.0011        # Omega_m h^2
OMBH2_PLANCK = 0.02237                               # Omega_b h^2
OMCH2_PLANCK = 0.1200                                # Omega_c h^2
AGE_PLANCK, SIG_AGE_PLANCK = 13.797, 0.023           # age, Gyr
Z_STAR_PLANCK = 1089.92                              # redshift of last scattering

# ---------------------------------------------------------------------------------------------------------
# Age of the oldest globular clusters (Valcin et al. 2021, JCAP 08, 017), Gyr
# ---------------------------------------------------------------------------------------------------------
AGE_GC, SIG_AGE_GC_STAT, SIG_AGE_GC_SYS = 13.32, 0.10, 0.23
SIG_AGE_GC_SYS_CONSERVATIVE = 0.33                   # the larger systematic given there, from the colour-magnitude
                                                     # diagram alone (0.23 uses spectroscopic metallicities)
SIG_AGE_GC = math.hypot(SIG_AGE_GC_STAT, SIG_AGE_GC_SYS)
SIG_AGE_GC_CONSERVATIVE = math.hypot(SIG_AGE_GC_STAT, SIG_AGE_GC_SYS_CONSERVATIVE)
Z_FORMATION_GC = (11.0, 30.0)                        # formation redshifts (Cimatti and Moresco 2023)

# ---------------------------------------------------------------------------------------------------------
# Determinations of Omega_m in flat LCDM
# ---------------------------------------------------------------------------------------------------------
OM_PANTHEON, SIG_OM_PANTHEON = 0.334, 0.018          # Pantheon+ SNe Ia alone (Brout et al. 2022, ApJ 938, 110)
OM_DESI_BAO, SIG_OM_DESI_BAO = 0.2975, 0.0086        # DESI DR2 BAO alone (arXiv:2503.14738, Table V)
OM_DESI_BAO_CMB, SIG_OM_DESI_BAO_CMB = 0.3027, 0.0036  # DESI DR2 BAO + CMB (arXiv:2503.14738, Table V)

# ---------------------------------------------------------------------------------------------------------
# Published hyperconical values
# ---------------------------------------------------------------------------------------------------------
# Monjo 2018, PRD 98, 043508, Sect. D.3: real part of Omega_m in the complex-conjugate second-order solution
OM_PRD2018 = 0.306192
# Monjo and Campoamor-Stursberg 2023, CQG 40, 195006: Omega_m of the local and global schemes, and the
# products F_t = t0 H0 of the six cases
OM_MCS2023_LOCAL = 1 / 3
OM_MCS2023_GLOBAL = 0.297518
FT_MCS2023 = (0.935881, 0.951745, 0.9663756, 0.9579073, 0.963691, 0.971050)   # Table 1
SIGMA_T_MCS2023 = 2.416113322    # |sigma_t| at which c_alpha and c_omega vanish, Appendix A; quoted as (1)

# ---------------------------------------------------------------------------------------------------------
# Hyperconical CMB fit: H_HMG(0) in km/s/Mpc from the profile of the x0HMG fit to Planck TT over the fixed
# H_HMG(0), minimum and Delta chi2 = 1 interpolated (Monjo, cmb_hyperconical analysis, h0_profile.py)
# ---------------------------------------------------------------------------------------------------------
H0_HMG_CMB, SIG_H0_HMG_CMB = 67.80, 0.34

# ---------------------------------------------------------------------------------------------------------
# Cosmography (Luongo and Muccino 2024, A&A 690, A40, Table V): series up to s0, DESI-BAO+OHD+SNe,
# r_d = 148 Mpc (Delta = 0, the best r_d of that combination); (value, upper error, lower error)
# ---------------------------------------------------------------------------------------------------------
COSMOGRAPHY_LM2024 = {"q": (-0.50, 0.06, 0.08), "j": (0.57, 0.14, 0.07), "s": (-0.49, 0.14, 0.21)}

# ---------------------------------------------------------------------------------------------------------
# The theorem at k = 1 and varrho = 1 (power class, Table tab:varrho)
# ---------------------------------------------------------------------------------------------------------
C1_APP = 1 / 9 + 1 / (2 * math.pi)       # Eq. eq:crit at k = 1, varrho = 1 (check_arc_base.py)
Q_APP = -2 * C1_APP                      # Theorem thm:generalform (check_minimality_and_k.py)
OM_APP = 2 * (1 + Q_APP) / 3             # Eq. eq:prediction, flat comparator without radiation
T0_APP = (2 / (3 * math.sqrt(1 - OM_APP))
          * math.asinh(math.sqrt((1 - OM_APP) / OM_APP)))   # T(0) = F_t, clock age of the comparator over tau0
