"""Does w_3 = -1/12 for the second variant of the PRD 2018 reproduce its published constants?

The manuscript says that F = 2 arctan(gamma' Delta / 2) is the power class carrying the envelope
W(xi) = 2 arctan(xi/2), hence varrho = 1 and w_3 = -1/12.  That is a claim about a published
paper, so it is checked against what the paper prints rather than against the series alone.

Source: Monjo, PRD 98 (2018) 103520, Eq. (242-243) of the local TeX, which gives

    Omega_r = [9 alpha^2 k - 2 alpha sqrt(k) gamma_k - 3 alpha k] / (2 gamma_k^2) + omega_r ,

    omega_Lambda = 1/2   or  (6+k)/12,
    omega_m      = 0     or  -k/3,
    omega_r      = 1/2   or  (2+k)/4,

the first of each pair for the variant without envelope and the second for the arctan one.  The
test: feed w_3 = 0 and w_3 = -1/12 into the jet machinery and see whether the three constants
come out, for every k and not only at k = 1.  The PRD 2018 takes the comoving arc d as base
distance (j = 2), so its densities are those of the jet lemma with that base; with the optical
base D_M of the theorem (j_base = k - 1) every constant moves by a k-dependent amount, checked
in part E.
"""
import sympy as sp

k, al, w3 = sp.symbols("k alpha w_3", positive=True), sp.Symbol("alpha"), sp.Symbol("w_3")
k = sp.Symbol("k", positive=True)
gk = sp.Symbol("gamma_k", positive=True)

# the class, at varrho = 1 (the power map)
c1 = sp.sqrt(k)*al/gk                                   # c_1 = sqrt(k) L_1 / gamma_k, L_1 = alpha
c2 = c1**2/2 + sp.sqrt(k)*1*c1/(2*gk) + k*w3            # eq:fclass with varrho = 1

# the attributed densities with the comoving arc as base (j = 2), as in the PRD 2018
Om_r = sp.expand(6*c1**2 - c1 + sp.Rational(1, 2) - 3*c2)
Om_m = sp.expand(4*c2 - 8*c1**2)
Om_L = sp.expand(1 - Om_m - Om_r)

print("=" * 94)
print("A. the attributed densities of the power class, as functions of alpha, k and w_3")
print("=" * 94)
for nm, e in (("Omega_r", Om_r), ("Omega_m", Om_m), ("Omega_Lambda", Om_L)):
    print(f"  {nm:<13} = {sp.collect(e, al)}")

print()
print("=" * 94)
print("B. the alpha-dependent part of Omega_r, against Eq. (242) of the PRD 2018")
print("=" * 94)
published = (9*al**2*k - 2*al*sp.sqrt(k)*gk - 3*al*k)/(2*gk**2)
mine = sp.expand(Om_r - Om_r.subs(al, 0))               # everything that carries alpha
print(f"  published : {sp.simplify(published)}")
print(f"  here      : {sp.simplify(mine)}")
assert sp.simplify(mine - published) == 0, "the alpha-dependent part does not match"
print("  identical, for every k and every alpha.")

print()
print("=" * 94)
print("C. the constants, against Eq. (243) of the PRD 2018")
print("=" * 94)
CASES = [("(a) no envelope,   w_3 = 0",      sp.Integer(0),
          sp.Rational(1, 2), sp.Integer(0), sp.Rational(1, 2)),
         ("(b) arctan,        w_3 = -1/12",  sp.Rational(-1, 12),
          (2 + k)/4, -k/3, (6 + k)/12)]
print(f"  {'variant':<32} {'omega_r':<14} {'omega_m':<12} {'omega_Lambda':<14}")
for nm, wv, pr, pm, pL in CASES:
    mr = sp.simplify(Om_r.subs({al: 0, w3: wv}))
    mm = sp.simplify(Om_m.subs({al: 0, w3: wv}))
    mL = sp.simplify(Om_L.subs({al: 0, w3: wv}))
    print(f"  {nm:<32} {str(mr):<14} {str(mm):<12} {str(mL):<14}")
    assert sp.simplify(mr - pr) == 0, f"omega_r: {mr} vs {pr}"
    assert sp.simplify(mm - pm) == 0, f"omega_m: {mm} vs {pm}"
    assert sp.simplify(mL - pL) == 0, f"omega_Lambda: {mL} vs {pL}"
print()
print("  All three published constants are reproduced, for every k, by w_3 = 0 and w_3 = -1/12.")
print("  So w_3 = -1/12 is not a statement about k = 1 only: its k-dependence is what turns")
print("  omega_r = 1/2 into (2+k)/4, omega_m = 0 into -k/3 and omega_Lambda = 1/2 into (6+k)/12.")

print()
print("=" * 94)
print("D. the reading that would make it false")
print("=" * 94)
print("  If the envelope acted on the DISTANCE variable u = sqrt(k) gamma' Delta rather than on")
print("  the angular xi = gamma' Delta, then 2 arctan(u/2), renormalised, would give")
u, g = sp.symbols("u gamma")
alt = sp.series(2*sp.atan(sp.sqrt(k)*g/2)/sp.sqrt(k), g, 0, 4).removeO()
print(f"    w_3 = {sp.simplify(alt.coeff(g, 3))}  instead of  -1/12")
w3_alt = sp.simplify(alt.coeff(g, 3))
assert sp.simplify(w3_alt + k/12) == 0
omr_alt = sp.simplify(Om_r.subs({al: 0, w3: w3_alt}))
print(f"    and hence omega_r = {omr_alt}, which is (2+k)/4 only at k = 1.")
assert sp.simplify(omr_alt - (2 + k)/4) != 0
assert sp.simplify((omr_alt - (2 + k)/4).subs(k, 1)) == 0
print()
print("  The published general-k constants therefore settle the convention: the envelope acts on")
print("  the angular variable, and w_3 = -1/12 with no k in it.")

print()
print("=" * 94)
print("E. the same constants with the optical base D_M of the theorem")
print("=" * 94)
Om_r_opt = sp.expand(6*c1**2 - c1 + (k - 2)/2 - 3*c2)
Om_m_opt = sp.expand(2 - 2*k/3 + 4*c2 - 8*c1**2)
assert sp.simplify((Om_r_opt - Om_r) - (k - 3)/2) == 0
assert sp.simplify((Om_m_opt - Om_m) - 2*(3 - k)/3) == 0
assert sp.simplify((Om_r_opt - Om_r_opt.subs(al, 0)) - published) == 0
print("  the alpha-dependent part is the same; omega_r moves by (k-3)/2 and omega_m by 2(3-k)/3,")
print("  so the published constants are those of the comoving arc, and agree with the optical")
print("  base only at k = 3.")
print()
print("ALL CHECKS PASSED.")
