"""The sign of the apparent acceleration, derived: c_1 > 0 from the pole and the domain.

From check_why_not_c2.py,  c_1 = s Lambda_t t'(0)  with t'(0) = -nu t_0 < 0, so

    c_1 > 0   <=>   Lambda_t < 0   (the projection factor decreases with ambient time).

For a perspective projection with the pole at u = -a u_0 and the plane at u = u_0,

    Lambda = lambda_a = (1+a)/(T cos gamma + a),      T = t/t_0 ,

the t-dependence is explicit, so Lambda_t can be signed rather than assumed.  Two conditions
appear, and both are geometric: the pole must lie on the far side of the plane (1+a > 0), and the
domain must stay inside gamma < pi/2, which for gamma_k = arccos(1-k/2) means k < 2.

Notation of this script: s is the exponent alpha of eq:idfactor, Lambda the projection factor
Delta, and a the pole parameter zeta of eq:perspective.
"""
import sympy as sp

t, t0, gam, a, nu, k, s_ = sp.symbols("t t_0 gamma a nu k s", positive=True)
aa = sp.Symbol("a", real=True)

print("=" * 90)
print("A. sign of Lambda_t on the whole domain, not just at the observer")
print("=" * 90)
T = t/t0
lam = (1 + aa)/(T*sp.cos(gam) + aa)
dlam_dt = sp.simplify(sp.diff(lam, t))
print(f"  lambda_a = {lam}")
print(f"  d lambda_a / dt = {dlam_dt}")
print("  numerator sign: -(1+a) cos(gamma)/t_0,  denominator: (T cos gamma + a)^2 > 0")
print("  so   Lambda_t < 0   <=>   (1+a) cos(gamma) > 0   <=>   a > -1  and  gamma < pi/2")

print()
print("=" * 90)
print("B. when does the domain stay inside gamma < pi/2?")
print("=" * 90)
gk = sp.acos(1 - k/2)
print(f"  gamma_k = arccos(1 - k/2) < pi/2  <=>  1 - k/2 > 0  <=>  k < 2")
for kv in [1, sp.Rational(3,2), 2, 3]:
    print(f"     k = {float(kv):.2f}:  gamma_k = {float(sp.N(gk.subs(k, kv))):.6f}"
          f"   {'inside' if float(sp.N(gk.subs(k, kv))) < float(sp.pi/2) else 'OUTSIDE'}")

print()
print("=" * 90)
print("C. hence the sign, with nothing fitted")
print("=" * 90)
Lt = sp.simplify(sp.diff(lam, t).subs({t: t0, gam: 0}))
c1 = sp.simplify(s_*Lt*(-nu*t0))
print(f"  Lambda_t at the observer = {Lt}")
print(f"  c_1 = s Lambda_t t'(0) = {c1}")
assert sp.simplify(sp.sqrt(k)*c1.subs(nu, 1/sp.sqrt(k)) - s_/(1 + aa)) == 0, \
       "c_1 in distance units is not s/(1+a)"
assert sp.simplify(sp.diff(sp.sqrt(k)*c1.subs(nu, 1/sp.sqrt(k)), k)) == 0, "c_1 depends on k"
print("  [asserts: c_1 = s/(1+a) in distance units, and independent of k]")
print(f"  so for a > -1 and s > 0:  c_1 > 0,  q_app = {sp.simplify(-2*c1)} < 0")
print("\n  THEOREM (sign).  For an identification of the form eq:idfactor whose projection")
print("  factor is a perspective projection with the pole on the far side of the plane (a > -1),")
print("  in a domain with k < 2, the apparent deceleration parameter is NEGATIVE.  No fit, no")
print("  class, no tangency.")

print()
print("=" * 90)
print("D. the consistency check that makes this convincing")
print("=" * 90)
print(f"  {'case':<40}{'a':>9}{'1+a':>8}{'c_1':>11}{'q_app':>11}")
for lab, av in [("CQG 2023, stereographic", 1),
                ("gnomonic, pole at the centre", 0),
                ("pole giving the tangency slope", sp.Rational(-1,2)),
                ("pole sitting AT the tangency (sec. 71.3)", -7)]:
    c1v = float(sp.N(c1.subs({aa: av, s_: sp.Rational(1,2), nu: 1})))
    print(f"  {lab:<40}{float(av):>9.3f}{float(1+av):>8.3f}{c1v:>11.6f}{-2*c1v:>11.6f}")
print("\n  The last row is the one that gives DECELERATION, and it is exactly the one with")
print("  1 + a < 0: the pole would have to sit beyond the observer's own plane. Its")
print("  deceleration is therefore the sign condition at work, not an accident.")

print()
print("=" * 90)
print("E. why a global condition cannot do what the construction does")
print("=" * 90)
print("  No GLOBAL condition on the identification can fix c_1,")
print("  because c_1 is two-jet data: its witness adds A gamma'^3/(gamma_k - gamma') with A free,")
print("  which meets any global requirement for any c_1.  That witness is written directly as a")
print("  function of gamma'.  It is NOT of the form eq:idfactor with a perspective factor, so")
print("  it is outside the hypothesis here.  What fixes the sign is not a global condition but the")
print("  CONSTRUCTION: once the identification is a perspective factor sampled along the past")
print("  light cone, the sign of c_1 is the sign of (1+a) cos(gamma), and both factors are")
print("  geometry, not choice.")

print()
print("=" * 90)
print("F. and inverting: which pole does each target ask for?")
print("=" * 90)
print(f"  closed form:  c_1 = nu s/(1+a)   =>   a = nu s/c_1 - 1")
print(f"\n  {'target':<34}{'c_1':>10}{'q_app':>10}{'a needed (s=1/2, nu=1)':>26}")
for nm, c1t in [("stereographic pole a = 1", sp.Rational(1,4)),
                ("tangency, c_1 = 5/18", sp.Rational(5,18)),
                ("data, q_0 = -0.535", sp.Float("0.2675"))]:
    av = sp.nsimplify(sp.simplify(sp.Rational(1,2)/c1t - 1), rational=True)
    print(f"  {nm:<34}{float(c1t):>10.6f}{float(-2*c1t):>10.6f}{str(av):>26}")
print("\n  So the symplectic exponent with the stereographic pole is a parameter-free prediction,")
print("  q_0 = -1/2 against an observed -0.535: 6.5% low, with nothing adjusted.  The tangency")
print("  value corresponds to the clean rational a = 4/5, and the data to a = 0.869.  All three")
print("  poles sit just inside the antipode, which is where the first-order story is healthy;")
print("  the trouble stays at second order, in varrho and w_3.")
