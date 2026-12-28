# -*- coding: utf-8 -*-
"""Of two conditions on a projection factor, which is a consequence and which is independent.

The two are the slice term at the observer and expansiveness, Delta >= 1 on the whole chart.

Part A. The slice term. A chart of class `C^2` at the observer on each slice has
`partial_gamma' Delta = 0` there, by the regularity computation applied at fixed `t`
(Lemma lem:sliceterm). So `partial_gamma' Delta >= 0` is not an imposed inequality: it holds with
equality for any chart regular on the slices.

Part B. Expansiveness. This one is independent. The factor

    Delta(t,gamma') = (t_0/t) (1 - eps sin^2 gamma')

is even on the slice, hence `C^2` there with a vanishing slice term; along the cone it has
`d_gamma' Delta|_0 = 1 > 0`, so it gives an inferred acceleration; and it is positive throughout
the chart, so it is a projection factor in the sense of Definition def:projfactor. For
`eps = 9/10` it nevertheless drops below one over part of the chart, so it is not expansive.
A statement about the sign at every finite distance therefore needs expansiveness as a
hypothesis, and cannot inherit it from the geometry.
"""
import numpy as np
import sympy as sp

g = sp.Symbol("gamma", positive=True)
e = sp.Symbol("epsilon", positive=True)
gk = sp.pi / 3                               # gamma_k at k = 1
tt = sp.exp(-sp.sin(g))                      # t/t_0 along the cone, from d log t = -d r'

print("=" * 78)
print("A. The slice term is a consequence, not a condition")
print("=" * 78)
slice_factor = 1 - e * sp.sin(g) ** 2
d_slice = sp.simplify(sp.diff(slice_factor, g).subs(g, 0))
print("   an even slice factor has partial_gamma' at the observer :", d_slice)
assert d_slice == 0
print("   and Lemma lem:sliceterm gives the same for any chart C^2 on the slice, by the")
print("   regularity computation at fixed t. The inequality holds with equality.")

print()
print("=" * 78)
print("B. Expansiveness is independent of everything else")
print("=" * 78)
D = slice_factor / tt
d0 = sp.simplify(sp.diff(D, g).subs(g, 0))
print("   Delta = (t_0/t)(1 - eps sin^2 gamma')")
print("   d_gamma'Delta|_0 =", d0, " -> positive for every eps, so q_app < 0")
assert d0 == 1

print()
print("   %-10s %-16s %-16s %-12s %s" % ("eps", "Delta(gamma_k)", "min Delta", "positive?", "expansive?"))
print("   " + "-" * 72)
broken = None
for ev in [sp.Rational(1, 2), sp.Rational(3, 4), sp.Rational(9, 10)]:
    f = sp.lambdify(g, D.subs(e, ev), "numpy")
    xs = np.linspace(1e-9, float(gk) - 1e-9, 20000)
    ys = f(xs)
    pos, exp_ = ys.min() > 0, ys.min() >= 1
    print("   %-10s %-16.5f %-16.5f %-12s %s"
          % (ev, f(float(gk)), ys.min(), "yes" if pos else "NO", "yes" if exp_ else "NO"))
    if pos and not exp_:
        broken = (ev, xs[ys < 1])
assert broken is not None, "expected a positive, non-expansive member"
ev, below = broken
print()
print("   at eps = %s the factor stays positive but falls below one on" % ev)
print("   gamma' in [%.4f, %.4f], inside the chart [0, %.4f)."
      % (below.min(), below.max(), float(gk)))

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   Of the two conditions, the slice term is a consequence of regularity on the")
print("   slices; expansiveness is independent, since a projection factor")
print("   can be regular, positive and give an inferred acceleration while contracting")
print("   somewhere inside the chart. A finite-distance statement keeps it as a hypothesis.")
print()
print("ALL CHECKS PASSED.")
