"""Second-order matching, the published constants and the envelope, with the optical base D_M.

The arc base is the main one of the manuscripts (check_arc_base.py, check_arc_inverse.py); this script
checks the optical base, which they give as the alternative.

The base distance is D_M = D_L/(1+z) = z - z^2/2 + (1/2 - k/6) z^3 + O(z^4) (q_base = 0,
j_base = k - 1), and the inferred distance is D_app = D_M p(d)/d with p(d) = d + c_1 d^2 + c_2 d^3,
whose jet in the variable D_M is again (c_1, c_2).

A. Jet theorem and its inversion; densities for every k; the inverse map from (Omega_m, Omega_r).
B. Radiation-free locus, the values on it, and the bounds from non-negative densities.
C. The scalar m of the published inferred Hubble function H_hat^(2): omega_r = (m-1)/2 against a
   Friedmann comparator, m as a functional of the jet, and the power class with an envelope
   W(u) = u + w_3 u^3: omega_r = (k-2)/2 - 3k w_3, m = k - 1 - 6k w_3.  The published constants
   omega_r = 1/2 and (2+k)/4 (w_3 = 0 and -1/12) are those of the arc base (j_base = 2); with D_M
   every omega_r is lower by (3-k)/2.
D. The quadratic in c_1, its double root, the critical envelope coefficient w_3(k), the arctan scale
   u_0, the threshold m_crit(k), the identity envelope at k = 1, and the supremum of w_3(k).
E. The closed forms at the double root (unchanged by the base) and the numbers derived from them.
"""
import sympy as sp
import mpmath as mp

z = sp.Symbol("z")
k = sp.Symbol("k", positive=True)
c1, c2, w3, m, al = sp.symbols("c_1 c_2 w_3 m alpha", real=True)
Om, Or = sp.symbols("Omega_m Omega_r", real=True)
gk = sp.acos(1 - k/2)

DM = z - z**2/2 + (sp.Rational(1, 2) - k/6)*z**3
Dapp = sp.expand(sp.series(DM + c1*DM**2 + c2*DM**3, z, 0, 4).removeO())
Happ = sp.expand(sp.series(1/sp.diff(Dapp, z), z, 0, 3).removeO())

print("=" * 90)
print("A. jet theorem and densities")
print("=" * 90)
B2, B3 = Dapp.coeff(z, 2), Dapp.coeff(z, 3)
qapp = sp.expand(-2*B2 - 1); japp = sp.expand(12*B2**2 + 4*B2 - 6*B3 + 1)
assert qapp == -2*c1 and sp.expand(japp - (k - 1 - 2*c1 + 12*c1**2 - 6*c2)) == 0
print("  q_app = -2 c_1,  j_app =", sp.collect(japp, c1))
HF = sp.expand(sp.series(sp.sqrt(Om*(1 + z)**3 + Or*(1 + z)**4 + 1 - Om - Or), z, 0, 3).removeO())
sol = sp.solve([Happ.coeff(z, 1) - HF.coeff(z, 1), Happ.coeff(z, 2) - HF.coeff(z, 2)], [Om, Or], dict=True)
assert len(sol) == 1
Om_j, Or_j = sp.expand(sol[0][Om]), sp.expand(sol[0][Or])
assert sp.expand(Om_j - (2 - 2*k/3 + 4*c2 - 8*c1**2)) == 0
assert sp.expand(Or_j - (6*c1**2 - c1 + (k - 2)/2 - 3*c2)) == 0
OL_j = sp.expand(1 - Om_j - Or_j)
assert sp.expand(OL_j - (2*c1**2 + c1 - c2 + k/6)) == 0
assert sp.expand(sp.Rational(3, 2)*Om_j + 2*Or_j - 1 + 2*c1) == 0
print("  Omega_m =", Om_j, "; Omega_r =", Or_j, "; Omega_Lambda =", OL_j)
c1_inv = sp.Rational(1, 2) - sp.Rational(3, 4)*Om - Or
c2_inv = sp.expand(sp.solve(Om_j.subs(c1, c1_inv) - Om, c2)[0])
assert sp.expand(c2_inv - (2*c1_inv**2 + Om/4 + (k - 3)/6)) == 0
assert sp.expand(Or_j.subs({c1: c1_inv, c2: c2_inv}) - Or) == 0
print("  inverse: c_1 = 1/2 - 3/4 Omega_m - Omega_r, c_2 = 2 c_1^2 + Omega_m/4 + (k-3)/6")

print()
print("=" * 90)
print("B. radiation-free locus and bounds")
print("=" * 90)
ell = sp.expand(sp.solve(Or_j, c2)[0])
assert sp.expand(ell - (2*c1**2 - c1/3 + (k - 2)/6)) == 0
assert sp.expand(Om_j.subs(c2, ell) - sp.Rational(2, 3)*(1 - 2*c1)) == 0
assert sp.expand(japp.subs(c2, ell) - 1) == 0
print("  ell(c_1) =", ell, "; on it Omega_m = 2/3 (1 - 2 c_1) and j_app = 1, for every k")
lo_m = sp.solve(Om_j, c2)[0]; up_r = ell; up_L = sp.solve(OL_j, c2)[0]
assert sp.expand(lo_m - (2*c1**2 + (k - 3)/6)) == 0 and sp.expand(up_L - (2*c1**2 + c1 + k/6)) == 0
# compatibility: lo_m <= up_r and lo_m <= up_L
assert sp.solve(sp.Eq(lo_m, up_r), c1) == [sp.Rational(1, 2)]
assert sp.solve(sp.Eq(lo_m, up_L), c1) == [-sp.Rational(1, 2)]
print("  Omega_m >= 0: c_2 >= 2c_1^2 + (k-3)/6; Omega_r >= 0: c_2 <= ell; Omega_L >= 0: c_2 <= 2c_1^2 + c_1 + k/6")
print("  compatible iff -1/2 <= c_1 <= 1/2, independent of k; on the locus -1/4 <= c_1 <= 1/2")

print()
print("=" * 90)
print("C. the scalar m and the published constants")
print("=" * 90)
Hhat = 1 + (gk - 2*al*sp.sqrt(k))/gk*z + (5*al**2*k - 2*al*sp.sqrt(k)*gk - 3*al*k + m*gk**2)/(2*gk**2)*z**2
# matching to the comparator with S = 1, for arbitrary m (Omega_r split as in the published notation)
solH = sp.solve([Hhat.coeff(z, 1) - HF.coeff(z, 1), Hhat.coeff(z, 2) - HF.coeff(z, 2)], [Om, Or], dict=True)[0]
Or_H = sp.expand(solH[Or])
omega_r_of_m = sp.simplify(Or_H.subs(al, 0))
assert sp.simplify(omega_r_of_m - (m - 1)/2) == 0
assert sp.simplify(sp.diff(Or_H - (m - 1)/2, m)) == 0
print("  omega_r = (m - 1)/2, the alpha-independent part of Omega_r")
# m as a functional of the jet: first order alpha = c_1 gamma_k / sqrt(k), second order gives m
a_of_c1 = c1*gk/sp.sqrt(k)
assert sp.simplify(Hhat.coeff(z, 1).subs(al, a_of_c1) - Happ.coeff(z, 1)) == 0
m_jet = sp.simplify(sp.solve(Hhat.coeff(z, 2).subs(al, a_of_c1) - Happ.coeff(z, 2), m)[0])
assert sp.simplify(m_jet - (k - 1 + 3*c1**2 + 3*c1*sp.sqrt(k)/gk - 6*c2)) == 0
print("  m = k - 1 + 3 c_1^2 + 3 c_1 sqrt(k)/gamma_k - 6 c_2")
fclass = c1**2/2 + sp.sqrt(k)*c1/(2*gk) + k*w3                  # power class, varrho = 1
m_cls = sp.simplify(m_jet.subs(c2, fclass)); wr_cls = sp.simplify((m_cls - 1)/2)
assert sp.simplify(m_cls - (k - 1 - 6*k*w3)) == 0 and sp.simplify(wr_cls - ((k - 2)/2 - 3*k*w3)) == 0
print("  power class: m = k - 1 - 6k w_3, omega_r = (k-2)/2 - 3k w_3 (every alpha cancels)")
for wv, pub in ((0, sp.Rational(1, 2)), (sp.Rational(-1, 12), (2 + k)/4)):
    opt = sp.simplify(wr_cls.subs(w3, wv))
    arc = sp.simplify(opt + (3 - k)/2)                         # j_base = 2 instead of k - 1
    assert sp.simplify(arc - pub) == 0
    print(f"  w_3 = {wv}: optical omega_r = {sp.factor(opt)}, arc omega_r = {sp.factor(arc)} = published")
# the shift is half the difference of the two base jerks
assert sp.simplify((2 - (k - 1))/2 - (3 - k)/2) == 0

print()
print("=" * 90)
print("D. quadratic, double root, critical envelope")
print("=" * 90)
B = 2 + 3*sp.sqrt(k)/gk
wr = sp.Symbol("omega_r")
# Omega_r with c_2 = c_1^2/2 + sqrt(k) c_1/(2 gamma_k) + const, and omega_r the constant part
Or_cls = sp.expand(Or_j.subs(c2, fclass))
assert sp.simplify(Or_cls - (sp.Rational(9, 2)*c1**2 - B*c1/2 + wr_cls)) == 0
quad = 9*c1**2 - B*c1 + 2*(wr - Or)
assert sp.simplify(2*(Or_cls - Or) - quad.subs(wr, wr_cls)) == 0
disc = sp.expand(B**2 - 72*(wr - Or))
c1s = B/18
assert sp.simplify(c1s - (sp.Rational(1, 9) + sp.sqrt(k)/(6*gk))) == 0
w3crit = sp.simplify(sp.solve(disc.subs(wr, wr_cls).subs(Or, 0), w3)[0])
assert sp.simplify(k*w3crit - ((k - 2)/6 - B**2/216)) == 0
w3c1 = sp.N(w3crit.subs(k, 1), 30)
u0 = 1/sp.sqrt(-3*w3c1)
u0_closed = 6*sp.pi*sp.sqrt(2)/sp.sqrt(40*sp.pi**2 + 36*sp.pi + 81)
print(f"  c_1* = B/18; at k = 1, Omega_r = 0: w_3 = {float(w3c1):.9f}, u_0 = {float(u0):.9f}")
assert abs(float(w3c1) + 0.2762322767) < 1e-9 and abs(float(u0 - u0_closed)) < 1e-20
assert abs(float(u0) - 1.0985053) < 1e-7
# threshold m_crit: D >= 0 iff m <= m_crit = 2 Omega_r + 1 + B^2/36
mcrit = 2*Or + 1 + B**2/36
assert sp.simplify(mcrit - (2*Or + sp.Rational(10, 9) + sp.sqrt(k)/(3*gk) + k/(4*gk**2))) == 0
mc1 = sp.N(mcrit.subs({k: 1, Or: 0}), 20)
print(f"  m_crit(k=1, Omega_r=0) = {float(mc1):.9f}")
assert abs(float(mc1) - 1.657393660) < 1e-9
# the identity envelope w_3 = 0 at k = 1: m = 0 < m_crit, two real roots
D_id = sp.N(disc.subs(wr, wr_cls).subs({Or: 0, w3: 0, k: 1}), 20)
Bv = sp.N(B.subs(k, 1), 20)
cpm = [(Bv - sp.sqrt(D_id))/18, (Bv + sp.sqrt(D_id))/18]
print(f"  identity envelope at k = 1: m = 0, D = {float(D_id):.6f} > 0, roots c_1 = "
      f"{float(cpm[0]):.6f}, {float(cpm[1]):.6f}; q_app = {float(-2*cpm[0]):.6f}, {float(-2*cpm[1]):.6f}")
assert D_id > 0
# double root of the identity envelope: at which imposed radiation
Or_id = sp.N((wr_cls - B**2/72).subs({w3: 0, k: 1}), 20)
Or_arctan = sp.N((wr_cls - B**2/72).subs({w3: sp.Rational(-1, 12), k: 1}), 20)
print(f"  double root at Omega_r = {float(Or_id):.4f} (w_3 = 0) and {float(Or_arctan):.4f} (w_3 = -1/12)")
assert abs(float(Or_id) + 0.8287) < 5e-5 and abs(float(Or_arctan) + 0.5787) < 5e-5
# the bound (k - 1 - m_crit(k))/(6k) is the critical w_3(k)
bound = (k - 1 - mcrit.subs(Or, 0))/(6*k)
assert sp.simplify(bound - w3crit) == 0
f = sp.lambdify(k, w3crit, "mpmath")
mp.mp.dps = 30
ks = [1 + i*mp.mpf("0.0025") for i in range(1, 1200)]
vals = [f(kv) for kv in ks]
assert all(vals[i + 1] > vals[i] for i in range(len(vals) - 1))
dw = sp.diff(w3crit, k)
for kv in (sp.Rational(101, 100), 2, 3, sp.Rational(399, 100)):
    assert sp.N(dw.subs(k, kv)) > 0
w_left = sp.N(sp.limit(w3crit, k, 1, "+"), 12); w_2 = sp.N(w3crit.subs(k, 2), 12)
w_right = sp.N(sp.limit(w3crit, k, 4, "-"), 12)
print(f"  critical w_3(k) increasing on (1,4): {float(w_left):.6f} at k->1+, {float(w_2):.6f} at k=2,"
      f" {float(w_right):.6f} at k->4-")
assert abs(float(w_left) + 0.276232) < 1e-6
# the arc base for comparison: bound (2 - m_crit)/(6k)
arc_bound = (2 - mcrit.subs(Or, 0))/(6*k)
print(f"  arc base bound (2 - m_crit)/(6k): {float(sp.N(arc_bound.subs(k, 1))):.9f} at k=1,"
      f" {float(sp.N(sp.limit(arc_bound, k, 4, '-'))):.6f} at k->4-")
# in the arc reading the supremum over (1,4) is at k -> 1+, and gives the artanh scale of the published sigma_t
fa = sp.lambdify(k, arc_bound, "mpmath")
a_left = sp.N(sp.limit(arc_bound, k, 1, "+"), 15)
avals = [fa(kv) for kv in ks]
assert all(v < a_left for v in avals)
ustar = 1/sp.sqrt(3*a_left)
print(f"  arc supremum at k->1+: w_3 = {float(a_left):.6f}, u_star = {float(ustar):.6f};"
      f" least value {float(min(avals)):.6f} at k = {float(ks[avals.index(min(avals))]):.3f}")
assert abs(float(a_left) - 0.057101) < 1e-6 and abs(float(ustar) - 2.416113) < 1e-6
assert sp.simplify((arc_bound - w3crit).subs(k, 3)) == 0                 # the readings agree at k = 3
assert abs(float(sp.N(sp.limit(arc_bound, k, 4, '-'))) - 0.023973) < 1e-6
assert all(v > 0 for v in avals) and abs(float(sp.N(arc_bound.subs(k, 2))) - 0.032178) < 1e-6
assert abs(float(min(avals)) - 0.022628) < 1e-6 and abs(float(ks[avals.index(min(avals))]) - 3.76) < 3e-3
# the optical critical w_3 changes sign inside the range
k0 = sp.nsolve(w3crit, k, 2.5)
print(f"  optical critical w_3 vanishes at k = {float(k0):.5f}")
assert abs(float(k0) - 2.58343) < 1e-5

print()
print("=" * 90)
print("E. the closed forms at the double root")
print("=" * 90)
q_s = -2*c1s
Om_s = sp.Rational(2, 3)*(1 + q_s)
assert sp.simplify(Om_s - (sp.Rational(14, 27) - 2*sp.sqrt(k)/(9*gk))) == 0
vals = {"c1*": c1s, "q_app": q_s, "Omega_m": Om_s, "Omega_L": 1 - Om_s}
for nm, e in vals.items():
    print(f"  {nm:8s} k=1: {float(sp.N(e.subs(k, 1), 15)):.9f}   k=2: {float(sp.N(e.subs(k, 2), 15)):.6f}")
assert abs(float(sp.N(q_s.subs(k, 1))) + 0.540532108) < 1e-9
assert abs(float(sp.N(Om_s.subs(k, 1))) - 0.306311928) < 1e-9
assert abs(float(sp.N(q_s.subs(k, 2))) + 0.522328) < 1e-6
assert abs(float(sp.N(sp.limit(Om_s, k, 4, "-"))) - 0.377047) < 1e-6
a_s = sp.N((c1s*gk/sp.sqrt(k)).subs(k, 1), 15)
eps = sp.N((18*c1s/5 - 1).subs(k, 1), 15)
print(f"  alpha = {float(a_s):.9f}, eps = {float(eps):.9f}")
assert abs(float(a_s) - 0.283021950) < 1e-9 and abs(float(eps) + 0.027042205) < 1e-9
print("\nALL CHECKS PASSED.")
