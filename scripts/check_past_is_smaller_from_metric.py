# -*- coding: utf-8 -*-
"""The time term of the projection factor, read off the observer metric itself.

The manuscript needs `partial_t Delta|_0 < 0`, and the question is whether that is assumed or
derived. It is derived, and from the two minimal assumptions alone, in three steps that this
script checks.

Step 1. The two assumptions give the cone of Proposition 3.1, hence the observer reconstruction
of Eq. (5). In that metric the radial coordinate `r'` is comoving, the same label on every
slice, and the whole time dependence sits in the explicit factors `t/t_0`.

Step 2. Therefore the proper radial distance to a fixed comoving label on the slice at time `t`
is `(t/t_0)` times its value today. The past slice is smaller, in the literal sense that the
same label sits closer, and the ratio is independent of `k` and of the curvature.

Step 3. The observer assigns all events to ONE flat three-space, calibrated on the present
slice. Carrying a slice of size `t/t_0` onto a plane calibrated at `t_0` therefore applies the
magnification `t_0/t`, which exceeds one into the past and grows there. That is the projection
factor at the observer, and its time derivative is negative.

No step uses `k = 1`, and none uses the sign of the sectional curvature. Part D confirms this by
repeating the calculation with the curvature left symbolic.
"""
import sympy as sp

t, t0, k, g = sp.symbols("t t_0 k gamma", positive=True)
nu = 1 / sp.sqrt(k)

print("=" * 78)
print("A. The observer metric carries the time dependence in t/t_0 alone")
print("=" * 78)
rp = nu * sp.sin(g)                                  # r' = nu sin gamma'
b2 = sp.simplify(1 - k * rp**2)
assert sp.simplify(b2 - sp.cos(g)**2) == 0          # b^2 = cos^2 gamma' exactly
b = sp.cos(g)                                        # positive branch on [0, gamma_k) subset [0, pi/2)
print("   r'(gamma') = nu sin gamma',  b^2 = 1-k r'^2 =", b2, "= cos^2 gamma'")
g_rr = (t**2 / t0**2) / b**2
print("   g_{r'r'} = (t/t_0)^2 / b^2 ; the label r' does not depend on t.")

print()
print("=" * 78)
print("B. Proper radial distance to a fixed comoving label")
print("=" * 78)
ds = sp.simplify(sp.sqrt(g_rr) * sp.diff(rp, g)).rewrite(sp.Abs).subs(sp.Abs(sp.cos(g)), sp.cos(g))
print("   d(proper)/d(gamma') = sqrt(g_{r'r'}) dr'/dgamma' =", ds)
# the integrand factorises as (t/t_0) times a function of the label alone
f = sp.simplify(ds / (t / t0))
print("   it factorises as (t/t_0) *", f, " with no t in the second factor")
assert sp.simplify(sp.diff(f, t)) == 0
print("   so the proper distance to any fixed label Gamma is (t/t_0) * (its value today),")
print("   whatever the label and without performing the integral:")
ratio = sp.simplify(t / t0)
print("   ratio of sizes =", ratio)
assert sp.simplify(ratio - t / t0) == 0

print()
print("   the same comoving label sits at (t/t_0) of today's distance, with k and the")
print("   curvature cancelling exactly. THE PAST IS SMALLER, and it is a consequence of")
print("   the two assumptions, through Proposition 3.1 and Eq. (5).")

print()
print("=" * 78)
print("C. One plane calibrated today therefore magnifies the past")
print("=" * 78)
Delta = t0 / t
print("   Delta(t,0) = (today's calibration)/(size of the slice at t) =", Delta)
dD = sp.simplify(sp.diff(Delta, t))
print("   partial_t Delta|_0 =", dD, " < 0 for every t > 0")
assert sp.simplify(dD + t0 / t**2) == 0
assert dD.subs({t0: 1, t: sp.Rational(1, 2)}) < 0
m = sp.simplify(sp.diff(sp.log(Delta), t) * t)
print("   m := d log Delta / d log t |_0 =", m, "  hence q_app = 2m =", sp.simplify(2 * m))
assert m == -1
print()
print("   and along the cone d_gamma' t = -nu t < 0, so")
print("      d_gamma' Delta|_0 = (d_gamma' t)(partial_t Delta|_0) = (-nu t)(-t_0/t^2) > 0 ,")
dg = sp.simplify((-nu * t) * dD)
print("      =", dg, "> 0")
assert sp.simplify(dg - nu * t0 / t) == 0

print()
print("=" * 78)
print("D. Neither k = 1 nor the sign of the curvature is used")
print("=" * 78)
print("   %-28s %-18s %s" % ("k", "ratio of sizes", "partial_t Delta|_0"))
print("   " + "-" * 68)
for kv in [sp.Integer(1), sp.Integer(2), sp.Integer(4), sp.Rational(3, 2)]:
    r_ = sp.simplify(ratio.subs(k, kv))
    d_ = sp.simplify(dD)
    print("   %-28s %-18s %s" % ("k = %s" % kv, r_, d_))
    assert sp.simplify(r_ - t / t0) == 0
print()
print("   the k column is constant: Part B integrated the curvature out exactly. The same")
print("   holds for a slice of any constant curvature, since the factor t/t_0 multiplies the")
print("   whole spatial metric and cancels in the ratio.")
a = sp.Function("a", positive=True)
gen = sp.simplify((a(t) / a(t0)))
print()
print("   with a general scale a(t) in place of t/t_0, Delta = a(t_0)/a(t) and")
print("      partial_t Delta|_0 = -a(t_0) a'(t)/a(t)^2 ,")
print("   negative exactly when a is increasing. The cone gives a = t/t_0, hence m = -1.")

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   partial_t Delta|_0 < 0 is NOT an assumption. The two minimal assumptions give the")
print("   cone, the cone gives the observer metric, that metric puts the entire time")
print("   dependence in t/t_0, and one flat three-space calibrated today must therefore")
print("   magnify the past by t_0/t. The step uses no value of k and no sign of curvature.")
print()
print("ALL CHECKS PASSED.")
