# -*- coding: utf-8 -*-
"""The two items of cor:mechanisms give c_1 through different terms, and agree only at k = 1.

item 1, perspective : Delta = (1+zeta)/((t/t_0) cos gamma' + zeta) , even in gamma',
     so Delta'(0) comes ONLY from the time term  t'(0) d_t Delta.
item 2, pole        : Delta = E(gamma')/(1-gamma'/gamma_0) , with no t,
     so Delta'(0) comes ONLY from the angular term.

Part A shows that item 2 with gamma_0 = 1+zeta reproduces item 1 only at k = 1, and Part B
that 1+zeta is not the angle of any pole.
"""
import sympy as sp

g, z, k, al = sp.symbols("gamma zeta k alpha", positive=True)
nu = 1 / sp.sqrt(k)
t0 = 1

# along the cone, at the observer and with t_0 = 1: dt = -dr' and dr' = nu dgamma'  =>  t(gamma') = t_0 - nu gamma'
t_cone = t0 - nu * g

print("=" * 74)
print("item 1, PERSPECTIVE: Delta'(0) comes from the TIME term")
print("=" * 74)
D2 = (1 + z) / (t_cone / t0 * sp.cos(g) + z)
D2p0 = sp.simplify(sp.diff(D2, g).subs(g, 0))
c1_ii = sp.simplify(sp.sqrt(k) * al * D2p0)
print("  Delta'(0) =", sp.simplify(D2p0), "   [ = nu/(1+zeta) ]")
assert sp.simplify(D2p0 - nu / (1 + z)) == 0
print("  c_1 = sqrt(k) alpha Delta'(0) =", c1_ii)
assert sp.simplify(c1_ii - al / (1 + z)) == 0
print("  => c_1 = alpha/(1+zeta) .  NO sqrt(k): the curvature CANCELS.")

# the angular term vanishes, as the manuscript states
Dslice = (1 + z) / (sp.cos(g) + z)          # fixed t
assert sp.simplify(sp.diff(Dslice, g).subs(g, 0)) == 0
print("  (the angular term on a fixed-t slice is exactly 0, Delta even)")

print("\n" + "=" * 74)
print("item 2, POLE: Delta'(0) comes from the ANGULAR term")
print("=" * 74)
g0 = sp.symbols("gamma_0", positive=True)
E = sp.cos(g)                                # any even E with E(0)=1
D3 = E / (1 - g / g0)
D3p0 = sp.simplify(sp.diff(D3, g).subs(g, 0))
c1_iii = sp.simplify(sp.sqrt(k) * al * D3p0)
print("  Delta'(0) =", D3p0, "   [ = 1/gamma_0 ]")
assert sp.simplify(D3p0 - 1 / g0) == 0
print("  c_1 = sqrt(k) alpha Delta'(0) =", c1_iii)
assert sp.simplify(c1_iii - sp.sqrt(k) * al / g0) == 0
print("  => c_1 = sqrt(k) alpha/gamma_0 .  WITH sqrt(k).")

print("\n" + "=" * 74)
print("A) Item 2 with gamma_0 = 1+zeta, against item 1")
print("=" * 74)
claim = sp.sqrt(k) * al / (1 + z)            # what (iii) gives on setting gamma_0 = 1+zeta
diff = sp.simplify(c1_ii - claim)
print("  item 1           : c_1 =", c1_ii)
print("  item 2, g0=1+z   : c_1 =", claim)
print("  difference    :", diff, "  = (1 - sqrt(k)) alpha/(1+zeta)")
assert sp.simplify(diff - (1 - sp.sqrt(k)) * al / (1 + z)) == 0
assert sp.simplify(diff.subs(k, 1)) == 0
print("  => they agree ONLY at k = 1. For k != 1 a sqrt(k) is left over.")

print("\n" + "=" * 74)
print("B) In item 1, is '1+zeta' the pole angle?  Where does the pole actually lie?")
print("=" * 74)
print("  The pole of the perspective sits where the denominator vanishes:")
print("    (t/t_0) cos gamma' + zeta = 0")
print("  On the slice t = t_0 this gives gamma' = arccos(-zeta), not 1+zeta:")
for zv in [0, sp.Rational(1, 2), 1]:
    ang = sp.acos(-zv)
    print("    zeta = %-4s ->  arccos(-zeta) = %-22s = %.4f   while 1+zeta = %.4f"
          % (zv, ang, float(ang), float(1 + zv)))
    assert abs(float(ang) - float(1 + zv)) > 1e-3
print("  => '1+zeta' is NOT a pole angle at all.")

print("\n  And along the cone, inside the chart, the perspective has no pole at all:")
den = (t_cone / t0 * sp.cos(g) + z).subs({k: 1, z: 1})
gk = float(sp.acos(sp.Rational(1, 2)))
vals = [(x, float(den.subs(g, x))) for x in [0, 0.3, 0.6, 0.9, gk]]
for x, v in vals:
    print("    gamma' = %.4f  ->  denominator = %.4f" % (x, v))
assert all(v > 0 for _, v in vals)
print("  => at k=1, zeta=1 the denominator does not vanish on [0, gamma_k): Delta is REGULAR.")

print("\n" + "=" * 74)
print("CONCLUSION: the two items are different expressions.")
print("  1. Item 1 has no sqrt(k), item 2 has one. They agree only at k=1.")
print("  2. In item 1 the '1+zeta' comes from d_t Delta, not from any angular pole.")
print("=" * 74)
