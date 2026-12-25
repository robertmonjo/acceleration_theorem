"""What the envelope W of Eq. (eq:construction) has to satisfy, and where an arctan one lands.

The manuscript writes the identification as F(gamma') = W(gamma' Delta) with W(xi) = xi + w_3 xi^3
+ ... and says only that W is independent of the class parameter s.  The series as written already
encodes three conditions that are never stated, and one of them carries the whole of Table 1:

  (i)   W(0) = 0 and W'(0) = 1, so that the envelope does not rescale the distance at the
        observer;
  (ii)  W''(0) = 0, that is W odd through third order.  This is NOT cosmetic: a quadratic term is
        exactly degenerate with the shape parameter, varrho -> varrho + 2 gamma_k w_2, so with
        w_2 free the contact point, and hence Omega_m, could be given any value whatever;
  (iii) W of class C^3, since w_3 is a third derivative.

Condition (ii) has the same origin as "regularity at the observer makes Lambda even in gamma'" in
Proposition (prop:parity): the radial map must be odd in gamma', so Lambda is even AND W is odd.
It is a consequence of regularity, not a new hypothesis, but it is load-bearing and unwritten.

The script then answers the question the conditions exist for: an arctan envelope, as in variant
(b) of the PRD 2018, is admissible, is odd, contributes only w_3, and leaves varrho untouched.
Part D puts the same statement in the language of the double root, which is what the PRD 2018
turns on: the envelope does not decide whether a double root exists, it decides at which imposed
radiation it sits, since omega_r = (k-2)/2 - 3k w_3 is the only place w_3 enters the discriminant.
The locus and omega_r are those of the optical base distance D_M (j_base = k - 1).
"""
import sympy as sp

g, k, w2, w3, b, rho = sp.symbols("gamma k w_2 w_3 b varrho", real=True)
L1, L2 = sp.symbols("L_1 L_2", real=True)
gk = sp.Symbol("gamma_k", positive=True)
c1s = sp.Symbol("c_1", real=True)

print("=" * 94)
print("A. what each condition on W buys, in the jet plane")
print("=" * 94)

# inner factor of the class, in the normalised angle ghat = gamma'/gamma_k
Delta = sp.series(sp.exp(L1*(g/gk) + L2*(g/gk)**2), g, 0, 3).removeO()
W = lambda xi: xi + w2*xi**2 + w3*xi**3
F = sp.expand(sp.series(W(g*Delta), g, 0, 4).removeO())
c1ang, c2ang = sp.simplify(F.coeff(g, 2)), sp.simplify(F.coeff(g, 3))
print(f"  c_1 (angular) = {c1ang}")
print(f"  c_2 (angular) = {sp.expand(c2ang)}")
assert sp.simplify(c1ang - (L1/gk + w2)) == 0

# distance units: c_1 = sqrt(k) c_1ang, c_2 = k c_2ang; then eliminate L_1 on the class L_2 = rho L_1/2
c1 = sp.sqrt(k)*c1ang
c2 = k*c2ang.subs(L2, rho*L1/2)
L1sol = sp.solve(sp.Eq(c1s, c1), L1)[0]
f = sp.expand(sp.simplify(c2.subs(L1, L1sol)))
f = sp.collect(sp.expand(f), c1s)
lead = sp.simplify(f.coeff(c1s, 2))
lin = sp.simplify(f.coeff(c1s, 1))
print()
print(f"  f(c_1) = {f}")
print(f"    leading coefficient : {lead}")
print(f"    linear coefficient  : {sp.simplify(lin)}")
assert sp.simplify(lead - sp.Rational(1, 2)) == 0, "the 1/2 survives w_2"
assert sp.simplify(lin - sp.sqrt(k)*(rho/(2*gk) + w2)) == 0
print()
print("  The leading 1/2 survives a quadratic envelope, but the LINEAR coefficient does not:")
print("  it is sqrt(k)(varrho/(2 gamma_k) + w_2) instead of sqrt(k) varrho/(2 gamma_k).  So")
print("        varrho_effective = varrho + 2 gamma_k w_2 ,")
print("  and a quadratic term in the envelope is indistinguishable from a different shape of the")
print("  inner factor.  With w_2 free, varrho is not a property of Delta, the contact point is")
print("  not determined by the class, and Table 1 says nothing.")
rho_eff = sp.simplify(2*gk*sp.simplify(lin)/sp.sqrt(k))
assert sp.simplify(rho_eff - (rho + 2*gk*w2)) == 0

print()
print("  Which of the three conditions actually protects varrho?  Carry a general W'(0) = w_1 and")
print("  renormalise the identification, as one must, so that F'(0) = 1:")
w1 = sp.Symbol("w_1", real=True)
Fg = sp.expand(sp.series((w1*(g*Delta) + w2*(g*Delta)**2 + w3*(g*Delta)**3)/w1, g, 0, 4).removeO())
c1g = sp.sqrt(k)*sp.simplify(Fg.coeff(g, 2))
c2g = k*sp.simplify(Fg.coeff(g, 3)).subs(L2, rho*L1/2)
fg = sp.collect(sp.expand(sp.simplify(c2g.subs(L1, sp.solve(sp.Eq(c1s, c1g), L1)[0]))), c1s)
rho_g = sp.simplify(2*gk*sp.simplify(fg.coeff(c1s, 1))/sp.sqrt(k))
print(f"    varrho_effective = {sp.expand(rho_g)}")
assert sp.simplify(rho_g - (rho + 2*gk*w2/w1)) == 0
assert sp.simplify(rho_g.subs(w2, 0) - rho) == 0
assert sp.simplify(fg.coeff(c1s, 0).subs(w2, 0) - k*w3/w1) == 0
print("    so w_1 only rescales w_2 and w_3 and never touches varrho, w_3 only moves the constant")
print("    term to k w_3/w_1, and w_2 alone contaminates varrho.  Coefficients beyond the cubic do")
print("    not enter the two-jet at all.  The condition that protects varrho is W''(0) = 0, and")
print("    nothing else on the envelope.")

print()
print("  With w_2 = 0 the manuscript's expression is recovered exactly:")
f0 = sp.expand(f.subs(w2, 0))
print(f"    f(c_1) = {sp.collect(f0, c1s)}")
assert sp.simplify(f0 - (c1s**2/2 + sp.sqrt(k)*rho*c1s/(2*gk) + k*w3)) == 0
print("    which is Eq. (eq:fclass).")

print()
print("=" * 94)
print("B. an arctan envelope is inside the class, and moves only w_3")
print("=" * 94)
xi = sp.Symbol("xi")
ser = sp.series(b*sp.atan(xi/b), xi, 0, 5).removeO()
print(f"  W(xi) = b arctan(xi/b) = {sp.expand(ser)}")
assert sp.simplify(ser.coeff(xi, 1) - 1) == 0
assert sp.simplify(ser.coeff(xi, 2)) == 0 and sp.simplify(ser.coeff(xi, 4)) == 0
w3arc = sp.simplify(ser.coeff(xi, 3))
print(f"    W(0)=0, W'(0)=1, W''(0)=0, W odd, and w_3 = {w3arc}")
assert sp.simplify(w3arc + 1/(3*b**2)) == 0
assert sp.simplify(w3arc.subs(b, 2) + sp.Rational(1, 12)) == 0
print(f"    at b = 2 this is variant (b) of the PRD 2018: w_3 = -1/12")
print()
print("  varrho belongs to the inner factor alone, so an envelope cannot change it.  The power")
print("  class and an arctan envelope are therefore not alternatives: variant (b) IS the power")
print("  class wearing an arctan envelope, varrho = 1 and w_3 = -1/12.  Every real arctan")
print("  envelope has w_3 = -1/(3b^2) < 0.")

print()
print("=" * 94)
print("C. the tangency fixes w_3, and with the optical base it is a real arctan envelope")
print("=" * 94)
# eq:locus with the optical base distance D_M (j_base = k - 1)
locus = 2*c1s**2 - c1s/3 + (k - 2)/6
fc = c1s**2/2 + sp.sqrt(k)*rho*c1s/(2*gk) + k*w3
c1star = sp.Rational(1, 9) + sp.sqrt(k)*rho/(6*gk)
assert sp.simplify((sp.diff(fc, c1s) - sp.diff(locus, c1s)).subs(c1s, c1star)) == 0
print(f"  slope matching is solved by c_1* = {c1star}, which is Eq. (eq:crit)")
w3crit = sp.simplify(sp.solve(sp.Eq(fc.subs(c1s, c1star), locus.subs(c1s, c1star)), w3)[0])
print(f"  value matching then fixes the envelope: w_3crit = {w3crit}")
varpi = 2 + 3*sp.sqrt(k)*rho/gk
assert sp.simplify(k*w3crit - ((k - 2)/6 - varpi**2/216)) == 0
SUB = {k: 1, gk: sp.pi/3, rho: 1}
w1 = sp.simplify(w3crit.subs(SUB))
print(f"    at k = 1, varrho = 1 :  w_3crit = {float(w1):.10f}")
assert abs(float(w1) + 0.276232) < 1e-6
u0 = 1/sp.sqrt(-3*w1)
print(f"    w_3crit < 0: the arctan envelope b arctan(xi/b) with b = u_0 = {float(u0):.10f}")
assert abs(float(u0) - 1.0985053) < 1e-7
assert sp.simplify(u0 - 6*sp.pi*sp.sqrt(2)/sp.sqrt(40*sp.pi**2 + 36*sp.pi + 81)) == 0
print()
print("  So w_3 is not free: varrho fixes the contact point and the tangency fixes the envelope.")
print("  w_3crit < 0, hence neither the bare power map (w_3 = 0) nor the arctan envelope of the")
print("  PRD 2018 (b = 2, w_3 = -1/12) is tangent to the radiation-free locus; the arctan envelope")
print("  at the smaller scale b = u_0 is.")

print()
gap = sp.simplify((3*(locus - fc)).subs(SUB))
floor = sp.simplify(gap.subs(c1s, c1star.subs(SUB)))
print(f"  attributed radiation Omega_r = 3[locus - f], minimised at c_1 = c_1*:")
print(f"    min Omega_r = 3(w_3crit - w_3) = {sp.simplify(floor)}")
assert sp.simplify(floor - 3*(w1 - w3)) == 0
expect = {"0": -0.8287, "-1/12": -0.5787}
for nm, wv in (("no envelope,               w_3 = 0", sp.Integer(0)),
               ("arctan b = 2 (PRD 2018 b), w_3 = -1/12", sp.Rational(-1, 12)),
               ("arctan b = u_0,            w_3 = w_3crit", w1),
               ("arctan b = 1,              w_3 = -1/3", sp.Rational(-1, 3))):
    v = float(floor.subs(w3, wv))
    print(f"    {nm:<40} min Omega_r = {v:7.4f}")
    if str(wv) in expect:
        assert abs(v - expect[str(wv)]) < 5e-5        # the values quoted in the manuscript
assert abs(float(floor.subs(w3, w1))) < 1e-12
assert float(floor.subs(w3, sp.Rational(-1, 3))) > 0
print()
print("  The floor does not depend on the class parameter, so it cannot be tuned away by")
print("  choosing alpha.  Only one arctan scale makes the least attributed radiation vanish.")

print()
print("=" * 94)
print("D. the same statement in the language of the double root of the PRD 2018")
print("=" * 94)
Bk = 2 + 3*sp.sqrt(k)/gk
omr = (k - 2)/2 - 3*k*w3                  # the constant of the matching quadratic
Omr = sp.Symbol("Omega_r", real=True)     # the radiation IMPOSED on the comparator
Disc = Bk**2 - 72*(omr - Omr)
print(f"  P(c_1) = 9c_1^2 - B c_1 + 2(omega_r - Omega_r),  omega_r = (k-2)/2 - 3k w_3,  B = {Bk}")
print(f"  D = {sp.simplify(Disc)}")
print()
print("  The envelope enters the discriminant through omega_r and nowhere else, so the double")
print("  root D = 0 sits at the imposed radiation Omega_r = omega_r - B^2/72.  The envelope")
print("  therefore does not decide WHETHER there is a double root, it decides WHERE it is:")
B1 = float(Bk.subs(SUB))
for nm, wv in (("variant (a), no envelope,   w_3 = 0", sp.Integer(0)),
               ("variant (b), arctan b = 2,  w_3 = -1/12", sp.Rational(-1, 12)),
               ("radiation-free tangency,    w_3 = w_3crit", w1)):
    o = float(omr.subs({k: 1, w3: wv}))
    at = float(sp.solve(sp.Eq(Disc.subs({k: 1, gk: sp.pi/3, w3: wv}), 0), Omr)[0])
    print(f"    {nm:<42} omega_r = {o:7.4f}   D = 0 at Omega_r = {at:8.5f}")
    assert abs(at - float(floor.subs(w3, wv))) < 1e-12
w3_at_zero = sp.solve(sp.Eq(Disc.subs(SUB), 0).subs(Omr, 0), w3)[0]
assert abs(float(w3_at_zero) - float(w1)) < 1e-12
print()
print(f"  Requiring the double root to sit at Omega_r = 0 gives back w_3 = {float(w3_at_zero):.10f},")
print("  which is w_3crit of part C.  So the double root of the PRD 2018 and the tangency of")
print("  Proposition (prop:tangency) are one condition seen twice; what the envelope fixes is the")
print("  radiation at which it holds.  With the optical base, variant (a) puts it at -0.8287,")
print("  variant (b) at -0.5787, and only w_3 = w_3crit puts it at zero.")
print()
print("ALL CHECKS PASSED.")
