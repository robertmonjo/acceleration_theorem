# -*- coding: utf-8 -*-
"""How much of the growth clause of Definition 4.4 is a consequence of Proposition 4.6?"""
import sympy as sp

g = sp.Symbol("gamma", positive=True)
gk = sp.pi / 3                      # k = 1
s, e = sp.symbols("s epsilon", positive=True)

print("=" * 78)
print("A. The cone part: growth at the observer AND globally")
print("=" * 78)
print("   Prop 4.6 gives Delta(t,0) = t_0/t along the whole cone, and t decreases as the")
print("   angle grows, so the cone factor is increasing at EVERY angle, not only at 0.")
tc = 1 - g / sp.sqrt(sp.Integer(1))          # t/t_0 along the cone at k=1, to first order
Dc = sp.simplify(1 / tc)
print("   t/t_0 = %s  ->  Delta_cone = %s" % (tc, Dc))
d = sp.simplify(sp.diff(Dc, g))
print("   d/dgamma' = %s  > 0 on the chart" % d)
assert d.subs(g, sp.Rational(1, 4)) > 0
print("   so the LOCAL clause d_gamma'Delta|_0 >= 0 is a consequence, and so is the")
print("   monotonicity of the cone factor by itself.")

print()
print("=" * 78)
print("B. The global clause is NOT a consequence")
print("=" * 78)
print("   Prop 4.6 says nothing about the slice factor away from the observer. Take a")
print("   chart that is C^2 at the observer, so its slice term vanishes there, but that")
print("   contracts further out:")
print()
slice_f = 1 - e * g**2
D = sp.simplify(Dc * slice_f)
print("   Delta(gamma') = (cone) x (slice) = %s" % D)
dD = sp.simplify(sp.diff(D, g))
print("   d_gamma'Delta|_0 =", sp.simplify(dD.subs(g, 0)), " -> still non-negative, as Prop 4.6 says")
assert sp.simplify(dD.subs(g, 0) - 1) == 0
print()
print("   but at a finite angle inside the chart it can be negative:")
print("   %-12s %-16s %-16s %s" % ("epsilon", "d_gamma'Delta at pi/4", "Delta(pi/4)", "Delta > 1?"))
print("   " + "-" * 70)
found = False
for ev in [sp.Rational(1, 10), sp.Rational(1, 2), sp.Integer(1), sp.Integer(2)]:
    dv = sp.N(dD.subs({e: ev, g: sp.pi / 4}))
    Dv = sp.N(D.subs({e: ev, g: sp.pi / 4}))
    print("   %-12s %-16.5f %-16.5f %s" % (ev, float(dv), float(Dv), "yes" if Dv > 1 else "NO"))
    if dv < 0:
        found = True
assert found, "expected some epsilon to break monotonicity inside the chart"
print()
print("   so 'Delta > 1 at every angle' and 'd_gamma'Delta >= 0 at every angle' are")
print("   STRICTLY STRONGER than what Prop 4.6 delivers. They are used in exactly one")
print("   place, the finite-baseline half of the general theorem (q_sec(d) < 0 for all d).")

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   Of the growth clause of Definition 4.4:")
print("     - the value at the observer, d_gamma'Delta|_0 > 0, is a CONSEQUENCE of Prop 4.6")
print("       and should not be assumed;")
print("     - the global clause Delta > 1 on the whole chart is INDEPENDENT and must stay,")
print("       but as a named condition invoked where it is used, not as part of the")
print("       definition of a projection factor.")
print()
print("ALL CHECKS PASSED.")
