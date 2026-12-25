"""Every entry of the single table of Section 5, and the arithmetic that links them.

At k = 1 the contact point of the class with the radiation-free locus is c_1 = 1/9 + varrho/(2 pi),
and on the locus Omega_m = 2(1 - 2c_1)/3.  Composing the two gives a bijection between varrho and
Omega_m, so any determination of Omega_m can be read back as the varrho that the tangency selector
would need in order to reproduce it.  This script computes the table both ways and checks that the
two directions invert each other.
"""
import sympy as sp

k = sp.Integer(1)
gk = sp.acos(1 - k/2)                                # = pi/3
varrho, c1, Om = sp.symbols("varrho c_1 Omega_m", real=True)

c1_of_rho = sp.Rational(1, 9) + sp.sqrt(k)*varrho/(6*gk)
Om_of_c1 = sp.Rational(2, 3)*(1 - 2*c1)
c1_of_Om = sp.solve(sp.Eq(Om_of_c1, Om), c1)[0]
rho_of_c1 = sp.solve(sp.Eq(c1_of_rho, c1), varrho)[0]

print("=" * 92)
print("A. the two directions, symbolically")
print("=" * 92)
print(f"  c_1(varrho)   = {sp.nsimplify(sp.simplify(c1_of_rho))}")
print(f"  Omega_m(c_1)  = {sp.nsimplify(Om_of_c1)}")
print(f"  c_1(Omega_m)  = {sp.nsimplify(c1_of_Om)}")
print(f"  varrho(c_1)   = {sp.nsimplify(sp.simplify(rho_of_c1))}")
assert sp.simplify(rho_of_c1.subs(c1, c1_of_rho) - varrho) == 0
assert sp.simplify(c1_of_Om.subs(Om, Om_of_c1) - c1) == 0
print("  the two compositions are the identity.")


def row(name, rho=None, om=None, sig=None):
    if rho is not None:
        cv = c1_of_rho.subs(varrho, rho)
        ov = Om_of_c1.subs(c1, cv)
        rv = sp.Float(rho)
    else:
        ov = sp.Float(om)
        cv = c1_of_Om.subs(Om, ov)
        rv = rho_of_c1.subs(c1, cv)
    q = -2*cv
    ns = None if sig is None else (Om_pred - ov)/sig
    return name, sp.N(rv, 10), sp.N(cv, 10), sp.N(q, 10), sp.N(ov, 10), ns


Om_pred = Om_of_c1.subs(c1, c1_of_rho.subs(varrho, 1))
print()
print("=" * 92)
print("B. the table")
print("=" * 92)
rows = [
    row("power class  Delta=(1-g)^-a   (PRD 2018)", rho=1),
    row("pole class   Delta=exp(a g/(1-g))",        rho=2),
    row("CQG 2023, global scheme",                  om="0.297518"),
    row("CQG 2023, local scheme",                   om="0.333333"),
    row("DESI DR2  BAO+CMB   0.3070 +- 0.0050",     om="0.3070", sig=sp.Float("0.0050")),
    row("Planck 2018         0.3153 +- 0.0073",     om="0.3153", sig=sp.Float("0.0073")),
    row("DESI DR2  BAO alone 0.2975 +- 0.0086",     om="0.2975", sig=sp.Float("0.0086")),
    row("Pantheon+ SNe alone 0.3340 +- 0.0180",     om="0.3340", sig=sp.Float("0.0180")),
    row("DES-SN5YR SNe alone 0.3520 +- 0.0170",     om="0.3520", sig=sp.Float("0.0170")),
]
print(f"  {'source':<42} {'varrho':>9} {'c_1':>10} {'q_app':>11} {'Omega_m':>9} {'n_sigma':>8}")
for nm, rv, cv, q, ov, ns in rows:
    n = "" if ns is None else f"{float(ns):+8.2f}"
    print(f"  {nm:<42} {float(rv):>9.4f} {float(cv):>10.6f} {float(q):>11.6f} {float(ov):>9.6f} {n:>8}")

print()
print(f"  prediction at varrho = 1 : Omega_m = {sp.nsimplify(Om_pred)} = {float(Om_pred):.6f}")
assert sp.simplify(Om_pred - (sp.Rational(14, 27) - 2/(3*sp.pi))) == 0
assert abs(float(Om_pred) - 0.3063119277) < 1e-9
# the three published n_sigma of the manuscript
for om, sig, want in [("0.3070", "0.0050", -0.14), ("0.3153", "0.0073", -1.23),
                      ("0.2975", "0.0086", +1.02)]:
    got = float((Om_pred - sp.Float(om))/sp.Float(sig))
    assert abs(got - want) < 0.005, f"n_sigma {got} vs {want}"
print("  the three n_sigma reproduce the values already in the manuscript.")

print()
print("=" * 92)
print("C. the point of the table")
print("=" * 92)
data = [r for r in rows if r[5] is not None] + [r for r in rows if "CQG" in r[0]]
lo = min(float(r[1]) for r in data)
hi = max(float(r[1]) for r in data)
print(f"  every determination that is compatible with data, and both readings of the CQG 2023,")
print(f"  implies varrho in [{lo:.4f}, {hi:.4f}], that is within {100*max(hi-1, 1-lo):.1f}% of 1.")
assert 0.75 < lo and hi < 1.15
print(f"  varrho = 1 is the power class, whose pole sits at the edge gamma_k of the reconstruction.")
print(f"  varrho = 2 is excluded by data outright: it gives Omega_m = {float(rows[1][4]):.6f}.")
assert float(rows[1][4]) < 0.15
print(f"  The geometry bounds varrho to [{float(-13*gk/6):.4f}, {float(7*gk/3):.4f}] and no further.")
