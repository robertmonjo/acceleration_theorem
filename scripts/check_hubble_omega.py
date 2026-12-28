"""Does the Hubble tension also displace the density parameters?

The microwave background does not constrain H_0 and Omega_m separately: what it fixes tightly is
the physical matter density omega_m = Omega_m h^2.  Along that constraint H_0 and Omega_m are
anticorrelated, so a shift in H_0 propagates into Omega_m and, under flatness, into Omega_Lambda.
This script carries the propagation out with the published numbers, so that the size of the
displacement is computed rather than asserted.

    Planck 2018 TT,TE,EE+lowE+lensing:  H_0 = 67.36 +- 0.54,  Omega_m h^2 = 0.1430 +- 0.0011,
                                        Omega_m = 0.3153 +- 0.0073
    SH0ES 2022:                         H_0 = 73.04 +- 1.04
"""
import sympy as sp
from constants import (H0_LADDER, H0_PLANCK, OMH2_PLANCK, OM_PLANCK, SIG_H0_LADDER, SIG_H0_PLANCK,
                       SIG_OMH2_PLANCK, SIG_OM_PLANCK)

H_P, sH_P = sp.Float(str(H0_PLANCK)), sp.Float(str(SIG_H0_PLANCK))
wm, swm = sp.Float(str(OMH2_PLANCK)), sp.Float(str(SIG_OMH2_PLANCK))
Om_P, sOm_P = sp.Float(str(OM_PLANCK)), sp.Float(str(SIG_OM_PLANCK))
H_S, sH_S = sp.Float(str(H0_LADDER)), sp.Float(str(SIG_H0_LADDER))

print("=" * 88)
print("A. the tension in the expansion rate")
print("=" * 88)
diff = H_S - H_P
sig = sp.sqrt(sH_S**2 + sH_P**2)
print(f"  local ladder      H_0 = {H_S} +- {sH_S}")
print(f"  microwave         H_0 = {H_P} +- {sH_P}")
print(f"  difference            = {float(diff):.2f} +- {float(sig):.2f}   "
      f"=> {float(diff/sig):.1f} sigma")
assert 4.5 < float(diff/sig) < 5.5, "the quoted tension is not the 5 sigma of the source"

print()
print("=" * 88)
print("B. the same shift read as a shift in the density parameters")
print("=" * 88)
print("  The microwave background fixes omega_m = Omega_m h^2, not Omega_m and h separately.")
print("  Holding omega_m at its measured value and moving h to the local determination:")


def Om_of_H(H):
    return wm/(H/100)**2


Om_local = Om_of_H(H_S)
print()
print(f"  {'h':>8} | {'Omega_m':>10} | {'Omega_Lambda':>13}")
for name, H in [("Planck", H_P), ("SH0ES", H_S)]:
    Om = Om_of_H(H)
    print(f"  {float(H/100):>8.4f} | {float(Om):>10.4f} | {float(1 - Om):>13.4f}   ({name})")
print()
print(f"  consistency check: omega_m/h^2 at the Planck h reproduces its own Omega_m?")
print(f"      computed {float(Om_of_H(H_P)):.4f}   published {float(Om_P)} +- {float(sOm_P)}")
assert abs(float(Om_of_H(H_P)) - float(Om_P)) < float(sOm_P), "the Planck numbers are inconsistent"

shift = Om_of_H(H_P) - Om_local
print()
print(f"  moving H_0 from {float(H_P)} to {float(H_S)} lowers Omega_m by {float(shift):.4f},")
print(f"  that is by {float(shift/sOm_P):.1f} times the published uncertainty on Omega_m,")
print(f"  and raises Omega_Lambda from {float(1 - Om_of_H(H_P)):.4f} to {float(1 - Om_local):.4f}.")
assert float(shift) > 0.03

print()
print("=" * 88)
print("C. verdict")
print("=" * 88)
print("  The two statements are not independent. A tension in H_0 read at fixed omega_m is also a")
print("  tension in Omega_m and Omega_Lambda, of about six times the quoted uncertainty on")
print("  Omega_m.  They are the same disagreement expressed in two coordinates of the same fit,")
print("  not two separate pieces of evidence.")
print("  What is separate is the BAO-versus-microwave comparison, which is internal to")
print("  the late-time distances and does not use the local distance ladder at all.")
