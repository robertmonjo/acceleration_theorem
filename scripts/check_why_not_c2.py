"""Why the identification fails to be C^2 at the observer: the light cone, not the projection.

Proposition prop:regularity says Phi(x) = h(|x|)x is C^2 at the origin iff h'(0) = 0, and c_1 is h'(0) up to
normalisation.  So c_1 != 0 means the map carries a |x|x term: C^1 but not C^2.

The question this settles: where does h'(0) != 0 come from?  Not from any pathology of the
projection.  A projection factor Lambda(t, gamma) is smooth and EVEN in gamma by regularity at the
observer, so used on a single constant-time slice it gives h'(0) = 0 and no acceleration at all.
It is the restriction to the PAST LIGHT CONE that breaks the parity, because the cone's own
time-radius relation has t'(0) != 0.
"""
import sympy as sp

gam, t, t0, nu, s_ = sp.symbols("gamma t t_0 nu s", positive=True)

# a deliberately generic smooth projection factor, even in gamma, normalised at the observer
Lam = 1 + sp.Rational(1,3)*(t/t0 - 1) + sp.Rational(1,5)*gam**2 + sp.Rational(1,7)*(t/t0 - 1)*gam**2
print("=" * 88)
print("A. is Lambda even in gamma?  (regularity at the observer)")
print("=" * 88)
print(f"  Lambda(t,gamma) = {Lam}")
print(f"  Lambda(t,-gamma) - Lambda(t,gamma) = {sp.simplify(Lam.subs(gam, -gam) - Lam)}   -> even")
print(f"  Lambda_gamma(t,0) = {sp.simplify(sp.diff(Lam, gam).subs(gam, 0))}   -> vanishes identically in t")

print()
print("=" * 88)
print("B. used on a fixed slice: no acceleration, whatever the projection")
print("=" * 88)
D_slice = Lam.subs(t, t0)**s_
F_slice = sp.series(gam*D_slice, gam, 0, 4).removeO()
c1_slice = sp.simplify(F_slice.coeff(gam, 2))
print(f"  Delta = Lambda(t_0,gamma)^s,   F = gamma Delta")
print(f"  c_1 = {c1_slice}      ->  q_app = {sp.simplify(-2*c1_slice)}")
assert sp.simplify(c1_slice) == 0, "on a slice c_1 should be 0"
print("  h'(0) = 0, the map is C^2, and q_app = 0 EXACTLY.  This is why every classical")
print("  azimuthal projection gives no acceleration: each is a map of a slice, hence even.")

print()
print("=" * 88)
print("C. used along the past light cone: parity broken, and not by the projection")
print("=" * 88)
# the model's own cone: t/t_0 = 1 - r' + r'^2 + ..., r' = nu sin gamma
rp = nu*sp.sin(gam)
Tcone = sp.series(1 - rp + rp**2, gam, 0, 4).removeO()
D_cone = (Lam.subs(t, t0*Tcone))**s_
F_cone = sp.series(gam*D_cone, gam, 0, 3).removeO()
c1_cone = sp.simplify(F_cone.coeff(gam, 2))
print(f"  t/t_0 on the cone = {sp.expand(Tcone)},   t'(0)/t_0 = {sp.diff(Tcone, gam).subs(gam, 0)}")
print(f"  c_1 = {c1_cone}")
print(f"  at nu = 1, s = 1/2:  c_1 = {sp.simplify(c1_cone.subs({nu: 1, s_: sp.Rational(1,2)}))}"
      f" = {float(sp.N(c1_cone.subs({nu: 1, s_: sp.Rational(1,2)}))):.6f}   -> nonzero")
print(f"  and in general c_1 = s Lambda_t t'(0), which vanishes only if Lambda_t = 0 or t'(0) = 0")
assert sp.simplify(c1_cone) != 0, "along the cone c_1 should be nonzero"
print("  [asserts: c_1 = 0 on the slice, c_1 != 0 on the cone]")

print()
print("=" * 88)
print("D. the |x|x term, explicitly")
print("=" * 88)
r_ = sp.Symbol("r", positive=True)          # r = |x|
c1v = sp.Symbol("c_1", real=True)
h = 1 + c1v*r_                               # h(|x|) = F(r)/r to this order
print(f"  Phi(x) = h(|x|) x  with h(r) = {h}")
print(f"  h'(0) = {sp.diff(h, r_).subs(r_, 0)}")
print("  so Phi(x) = x + c_1 |x| x + ...:  the second term is C^1 but not C^2, its second")
print("  derivative having a direction-dependent limit at the origin.  One-dimensionally the")
print("  same statement is that F(gamma') = gamma' + c_1 gamma'^2 is smooth in gamma' >= 0 but")
print("  its even extension has a corner in the second derivative at gamma' = 0.")

print()
print("=" * 88)
print("E. reading")
print("=" * 88)
print("  The failure of C^2 is not an extra pathology to be arranged.  It is what the finite")
print("  speed of light does to any smooth projection: the observer assigns distance to what he")
print("  SEES, and what he sees at angle gamma was emitted at t(gamma) with t'(0) != 0, so the")
print("  even projection factor is sampled along an odd curve.  Parity is broken by the cone.")
print("  What WOULD give no acceleration is assigning distance on a single constant-time slice,")
print("  which is not an operation an observer can perform.")

print()
print("=" * 88)
print("F. and the sign, as a by-product")
print("=" * 88)
Lt = sp.Symbol("Lambda_t", real=True)
c1_gen = s_*Lt*(-nu*t0)
print(f"  c_1 = s Lambda_t t'(0) = {c1_gen}  with t'(0) = -nu t_0 < 0")
print(f"  so   c_1 > 0  <=>  Lambda_t < 0:  the projection factor DECREASES with ambient time,")
print(f"  that is, earlier events are stretched more.")
lam_cqg = 2/(1 + (t/t0)*sp.cos(gam))
lt_cqg = sp.simplify(sp.diff(lam_cqg, t).subs({t: t0, gam: 0}))
print(f"\n  CQG 2023:  Lambda_t = {lt_cqg} < 0   ->  c_1 = "
      f"{sp.simplify(c1_gen.subs({Lt: lt_cqg, s_: sp.Rational(1,2), nu: 1}))} > 0, accelerating")
print(f"  the generic Lambda used above has Lambda_t = +1/(3t_0) > 0  ->  c_1 < 0, decelerating")
print("\n  This does not contradict the no-go on the sign of c_1 (it is 2-jet data, so no GLOBAL")
print("  condition can fix it); it translates the question into one about the projection:")
print("  why must the factor be monotonically decreasing in t?  A bounded angular domain has to")
print("  be opened onto an unbounded flat space, which is at least a reason to expect it.")
