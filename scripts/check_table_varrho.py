"""Table tab:varrho and the comparison that follows it in Section sec:densities.

At k = 1 the contact point of the class with the radiation-free locus is c_1 = 1/9 + varrho/(6 gamma_k),
Eq. eq:crit, and on the locus Omega_m = 2(1 - 2c_1)/3, Eq. eq:prediction. Composing the two gives a
bijection between varrho and Omega_m, so a class fixes Omega_m through its shape and a determination of
Omega_m can be read back as the varrho that would reproduce it. The uncertainties of the determinations
are those of Omega_m, propagated through c_1 = 1/2 - (3/4) Omega_m.

Determinations of Omega_m (flat LCDM):
    Pantheon+ SNe Ia alone     0.334  +- 0.018    Brout et al. 2022, ApJ 938, 110
    DESI DR2 BAO alone         0.2975 +- 0.0086   DESI Collaboration 2025, arXiv:2503.14738, Table V
    DESI DR2 BAO + CMB         0.3027 +- 0.0036   DESI Collaboration 2025, arXiv:2503.14738, Table V
Schemes of Monjo & Campoamor-Stursberg 2023 (CQG 40, 195006): Omega_m = 1/3 (local) and 0.297518 (global).
"""
import sympy as sp
from constants import (OM_DESI_BAO, OM_DESI_BAO_CMB, OM_MCS2023_GLOBAL, OM_PANTHEON, SIG_OM_DESI_BAO,
                       SIG_OM_DESI_BAO_CMB, SIG_OM_PANTHEON)

k = sp.Integer(1)
gk = sp.acos(1 - k/2)                                # = pi/3
varrho, c1, Om = sp.symbols("varrho c_1 Omega_m", real=True)

c1_of_rho = sp.Rational(1, 9) + sp.sqrt(k)*varrho/(6*gk)
Om_of_c1 = sp.Rational(2, 3)*(1 - 2*c1)
c1_of_Om = sp.solve(sp.Eq(Om_of_c1, Om), c1)[0]
rho_of_c1 = sp.solve(sp.Eq(c1_of_rho, c1), varrho)[0]

print("=" * 96)
print("A. the two directions, symbolically")
print("=" * 96)
print(f"  c_1(varrho)   = {sp.nsimplify(sp.simplify(c1_of_rho))}")
print(f"  Omega_m(c_1)  = {sp.nsimplify(Om_of_c1)}")
print(f"  c_1(Omega_m)  = {sp.nsimplify(c1_of_Om)}")
print(f"  varrho(c_1)   = {sp.nsimplify(sp.simplify(rho_of_c1))}")
assert sp.simplify(rho_of_c1.subs(c1, c1_of_rho) - varrho) == 0
assert sp.simplify(c1_of_Om.subs(Om, Om_of_c1) - c1) == 0
assert sp.simplify(sp.diff(c1_of_Om, Om) + sp.Rational(3, 4)) == 0
assert sp.simplify(sp.diff(rho_of_c1.subs(c1, c1_of_Om), Om) + 3*sp.pi/2) == 0
print("  the two compositions are the identity; d c_1/d Omega_m = -3/4, d varrho/d Omega_m = -3 pi/2.")


def row(name, rho=None, om=None, sig=None):
    if rho is not None:
        cv = c1_of_rho.subs(varrho, rho)
        ov = Om_of_c1.subs(c1, cv)
        rv = sp.nsimplify(rho)
    else:
        ov = sp.nsimplify(om)
        cv = c1_of_Om.subs(Om, ov)
        rv = rho_of_c1.subs(c1, cv)
    s = None if sig is None else sp.nsimplify(sig)
    return dict(name=name, rho=rv, c1=cv, q=-2*cv, om=ov, sig=s)


def paren(x):
    """Uncertainty in units of the last digit of a value quoted to 4 decimals."""
    return int(round(float(x)*1e4))


print()
print("=" * 96)
print("B. the table")
print("=" * 96)
rows = {
    "power": row("Power class, Delta^alpha = (1 - g)^(-alpha)", rho=1),
    "centre": row("Perspective factor from the centre, zeta = 0", rho=gk),
    "local": row("Hyperconical model, local scheme", om=sp.Rational(1, 3)),
    "pantheon": row("Obs: Pantheon+ SNe Ia alone", om=str(OM_PANTHEON), sig=str(SIG_OM_PANTHEON)),
    "global": row("Hyperconical model, global scheme", om=str(OM_MCS2023_GLOBAL)),
    "desi": row("Obs: DESI DR2 BAO alone", om=str(OM_DESI_BAO), sig=str(SIG_OM_DESI_BAO)),
    "desicmb": row("Obs: DESI DR2 BAO + CMB", om=str(OM_DESI_BAO_CMB), sig=str(SIG_OM_DESI_BAO_CMB)),
}
print(f"  {'entry':<46} {'varrho':>16} {'c_1':>14} {'q_app':>15} {'Omega_m':>14}")
for r in rows.values():
    if r["sig"] is None:
        print(f"  {r['name']:<46} {float(r['rho']):>16.4f} {float(r['c1']):>14.6f} "
              f"{float(r['q']):>15.6f} {float(r['om']):>14.6f}")
    else:
        s = r["sig"]
        print(f"  {r['name']:<46} {float(r['rho']):>10.4f}({paren(3*sp.pi/2*s):>3}) "
              f"{float(r['c1']):>8.4f}({paren(sp.Rational(3, 4)*s):>3}) "
              f"{float(r['q']):>9.4f}({paren(sp.Rational(3, 2)*s):>3}) "
              f"{float(r['om']):>8.4f}({paren(s):>3})")

# the entries as the table prints them
want = {
    "power": (1, 0.270266, -0.540532, 0.306312),
    "centre": (1.0472, 0.277778, -0.555556, 0.296296),
    "local": (0.8727, 0.250000, -0.500000, 0.333333),
    "pantheon": (0.8695, 0.2495, -0.4990, 0.3340),
    "global": (1.0414, 0.276861, -0.553723, 0.297518),
    "desi": (1.0415, 0.2769, -0.5537, 0.2975),
    "desicmb": (1.0170, 0.2730, -0.5460, 0.3027),
}
for key, (r_, c_, q_, o_) in want.items():
    r = rows[key]
    for got, w in ((r["rho"], r_), (r["c1"], c_), (r["q"], q_), (r["om"], o_)):
        decimals = len(repr(float(w)).split(".")[1]) if "." in repr(float(w)) else 0
        tol = 0.5*10**(-max(decimals, 4)) + 1e-12
        assert abs(float(got) - w) <= tol, (key, float(got), w)
want_paren = {"pantheon": (848, 135, 270, 180), "desi": (405, 64, 129, 86), "desicmb": (170, 27, 54, 36)}
for key, w in want_paren.items():
    s = rows[key]["sig"]
    got = (paren(3*sp.pi/2*s), paren(sp.Rational(3, 4)*s), paren(sp.Rational(3, 2)*s), paren(s))
    assert got == w, (key, got, w)
assert sp.simplify(rows["power"]["om"] - (sp.Rational(14, 27) - 2/(3*sp.pi))) == 0
assert rows["centre"]["c1"] == sp.Rational(5, 18) and rows["centre"]["om"] == sp.Rational(8, 27)
print("  every entry, and every uncertainty in parentheses, reproduces the table.")

print()
print("=" * 96)
print("C. the comparison of Section sec:densities")
print("=" * 96)
obs = ["desi", "desicmb", "pantheon"]
n_power = {o: abs(float((rows["power"]["om"] - rows[o]["om"])/rows[o]["sig"])) for o in obs}
n_centre = {o: abs(float((rows["centre"]["om"] - rows[o]["om"])/rows[o]["sig"])) for o in obs}
n_rho1 = {o: abs(float((rows[o]["rho"] - 1)/(3*sp.pi/2*rows[o]["sig"]))) for o in obs}
for o in obs:
    print(f"  {rows[o]['name']:<34} power class {n_power[o]:.2f} sigma   centre {n_centre[o]:.2f} sigma"
          f"   varrho = 1 at {n_rho1[o]:.2f} sigma")
assert max(n_power.values()) < 2
assert [round(n_centre[o], 1) for o in obs] == [0.1, 1.8, 2.1]
assert max(n_rho1.values()) < 1.6
span = sorted(float(rows[o]["rho"]) for o in obs)
assert (round(span[0], 4), round(span[-1], 4)) == (0.8695, 1.0415)
d_om = float((rows["pantheon"]["om"] - rows["desi"]["om"])/sp.sqrt(rows["pantheon"]["sig"]**2 + rows["desi"]["sig"]**2))
assert round(d_om, 1) == 1.8
print(f"  the power class lies within 2 sigma of the three; the factor from the centre at 0.1, 1.8 and 2.1 sigma;")
print(f"  the determinations span varrho from {span[0]:.4f} to {span[-1]:.4f}, none more than 1.6 sigma from varrho = 1;")
print(f"  Pantheon+ and DESI DR2 BAO alone differ by {d_om:.1f} sigma in Omega_m.")

pole = row("Pole class, Delta^alpha = exp[alpha g/(1 - g)]", rho=2)
assert round(float(pole["om"]), 6) == 0.094105
print(f"  pole class, varrho = 2: Omega_m = {float(pole['om']):.6f}")

lo, hi = -13*gk/(6*sp.sqrt(k)), 7*gk/(3*sp.sqrt(k))
assert sp.simplify(c1_of_rho.subs(varrho, lo) + sp.Rational(1, 4)) == 0
assert sp.simplify(c1_of_rho.subs(varrho, hi) - sp.Rational(1, 2)) == 0
assert (round(float(lo), 4), round(float(hi), 4)) == (-2.2689, 2.4435)
print(f"  non-negative Omega_m and Omega_Lambda bound varrho to [{float(lo):.4f}, {float(hi):.4f}] at k = 1.")

print("\ncheck_table_varrho: OK")
