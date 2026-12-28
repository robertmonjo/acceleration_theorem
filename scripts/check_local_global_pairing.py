"""Reading Table tab:varrho as local against local and global against global.

The two schemes of Ref. MonjoCS2023 are a local and a global one, and the determinations split the
same way: supernova samples on their own are a local measurement, while baryon acoustic
oscillations and the microwave background infer parameters over the whole past light cone.  This
script pairs them and measures how close each pair is, so that the agreement is quantified rather
than eyeballed.
"""
import sympy as sp
from constants import (OM_DESI_BAO, OM_MCS2023_GLOBAL, OM_MCS2023_LOCAL, OM_PANTHEON, SIG_OM_DESI_BAO,
                       SIG_OM_PANTHEON)

k = sp.Integer(1)
gk = sp.acos(1 - k/2)
c1, Om = sp.symbols("c_1 Omega_m", real=True)

Om_of_c1 = sp.Rational(2, 3)*(1 - 2*c1)
c1_of_Om = sp.solve(sp.Eq(Om_of_c1, Om), c1)[0]


def rho_of_Om(om):
    return sp.simplify(2*sp.pi*(9*c1_of_Om.subs(Om, sp.Float(om)) - 1)/9)


PAIRS = [
    ("local",  "Ref. MonjoCS2023, local scheme",  str(OM_MCS2023_LOCAL),
               "Pantheon+ SNe Ia alone",          str(OM_PANTHEON), str(SIG_OM_PANTHEON)),
    ("global", "Ref. MonjoCS2023, global scheme", str(OM_MCS2023_GLOBAL),
               "DESI DR2 BAO alone",              str(OM_DESI_BAO), str(SIG_OM_DESI_BAO)),
]

print("=" * 94)
print("A. each scheme against the determination of its own kind")
print("=" * 94)
print(f"  {'':<8} {'scheme':<34} {'varrho':>8}   {'determination':<26} {'varrho':>8}   {'gap':>8}")
gaps = []
for kind, sname, som, dname, dom, dsig in PAIRS:
    rs, rd = rho_of_Om(som), rho_of_Om(dom)
    gap = abs(float(rs - rd))
    gaps.append((kind, gap, float(rs), float(rd), float(dsig)))
    print(f"  {kind:<8} {sname:<34} {float(rs):>8.4f}   {dname:<26} {float(rd):>8.4f}   {gap:>8.4f}")

print()
print("=" * 94)
print("B. is the agreement inside the observational uncertainty?")
print("=" * 94)
for kind, gap, rs, rd, dsig in gaps:
    # propagate the uncertainty on Omega_m into varrho: d varrho / d Omega_m = -3 pi / 2
    srho = float(sp.Float(dsig)*3*sp.pi/2)
    print(f"  {kind:<8} gap {gap:.4f}   uncertainty on varrho {srho:.4f}   "
          f"=> {gap/srho:.2f} sigma")
    assert gap < srho, f"the {kind} pair is not within its own uncertainty"
print()
print("  Both pairs agree well inside the uncertainty of the determination, and the global pair")
print("  agrees to four decimal places.")

print()
print("=" * 94)
print("C. and the cross pairing, to see that the agreement is not automatic")
print("=" * 94)
rl_s, rl_d = rho_of_Om(PAIRS[0][2]), rho_of_Om(PAIRS[0][4])
rg_s, rg_d = rho_of_Om(PAIRS[1][2]), rho_of_Om(PAIRS[1][4])
cross1 = abs(float(rl_s - rg_d))
cross2 = abs(float(rg_s - rl_d))
print(f"  local scheme  against global determination : gap {cross1:.4f}")
print(f"  global scheme against local  determination : gap {cross2:.4f}")
print(f"  same-kind gaps were {gaps[0][1]:.4f} and {gaps[1][1]:.4f}.")
assert cross1 > 20*gaps[0][1] and cross2 > 20*gaps[1][1]
print()
print("  The cross pairings are more than twenty times worse, so the agreement is a property of")
print("  the local-to-local and global-to-global matching and not of the numbers being close in")
print("  general.  This is a coincidence of two numbers each, not a derivation: nothing here")
print("  explains why the schemes should land where the determinations do.")
