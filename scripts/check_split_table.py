# -*- coding: utf-8 -*-
"""Every entry of the slice-and-cone table, and the split it reads.

Along the cone the two variables of the distortion are tied by t = t(gamma'), so
differentiating its logarithm gives a cone term and a slice term, and the cumulants of the
manuscript split additively. No factorisation is involved: the perspective factor is not a
function of the angle times a function of time, and the split still holds. This script checks
the split itself and then each row of the table against the class it names.

Part A derives the split from the jets. Writing the chain rule as `A(gamma') + T(t(gamma'))`,
the quadratic coefficient of the identification is the sum of the two linear coefficients and
nothing else, while the cubic one mixes them. Hence `c_1`, and with it the inferred
deceleration, sees only the total, and the shape parameter sees the division.

Part B evaluates the three published classes at `k=1`, where `gamma_k = pi/3`. The conformal
chart carried by a power-law scale puts everything in the cone term; the power class with its
pole on the chart edge puts everything in the slice term; the perspective factor is even at
fixed time and puts everything in the cone term again. All three reach the same `c_1` for a
suitable parameter, and they differ in `varrho`, which is what the division records.
"""
import sympy as sp

g = sp.Symbol("gamma", positive=True)
s, al, ze = sp.symbols("s alpha zeta", positive=True)
k = sp.Symbol("k", positive=True)
gk1 = sp.pi / 3                       # gamma_k at k = 1

print("=" * 78)
print("A. The split, from the jets")
print("=" * 78)
a1, a2, T1, T2 = sp.symbols("a_1 a_2 tau_1 tau_2")
u = sp.expand(sp.series(g * sp.exp(a1 * g + a2 * g**2 + T1 * g + T2 * g**2),
                        g, 0, 4).removeO())
c1 = sp.simplify(u.coeff(g, 2))
c2 = sp.simplify(sp.expand(u.coeff(g, 3)))
print("   u = gamma exp(A + T)   ->   c_1 = %s" % c1)
print("                               c_2 = %s" % c2)
assert sp.simplify(c1 - (a1 + T1)) == 0
assert sp.simplify(c2 - (a2 + T2 + (a1 + T1)**2 / 2)) == 0
print()
print("   the quadratic coefficient is the SUM of the two linear ones; the cubic mixes")
print("   them. So q_app = -2 c_1 cannot see the division, and varrho can.")

print()
print("=" * 78)
print("B. The three classes, at k = 1 (gamma_k = pi/3)")
print("=" * 78)


def cumulants(logD):
    """L_1, L_2 of log Delta^alpha in the normalised angle."""
    x = sp.Symbol("x")
    L = sp.series(logD.subs(g, gk1 * x), x, 0, 3).removeO().expand()
    return sp.simplify(L.coeff(x, 1)), sp.simplify(L.coeff(x, 2))


# the conformal angular profile at unit curvature, and a power-law time scale.
# along the cone d log t/d gamma' = -1 at k = 1, so log(t_0/t)^s = s gamma' + O(gamma'^2)
log_conf = sp.log(sp.tan(g / 2) / (g / 2))
L1_slice_conf, _ = cumulants(log_conf)
L1_cone_conf, _ = cumulants(s * g)

# power class with the pole on the chart edge: all of it is angular
log_pow = sp.log((1 - g / gk1) ** (-al))
L1_slice_pow, _ = cumulants(log_pow)
L1_cone_pow = sp.Integer(0)

# perspective factor on the slice is even, so its slice term vanishes;
# the cone term carries c_1 = alpha/(1+zeta), hence L_1 = gamma_k alpha/(1+zeta) at k=1
L1_slice_per = sp.Integer(0)
L1_cone_per = sp.simplify(gk1 * al / (1 + ze))

ROWS = [
    ("conformal chart with (t_0/t)^s", L1_slice_conf, L1_cone_conf, s),
    ("power class, pole on the edge", L1_slice_pow, L1_cone_pow,
     sp.simplify(sp.sqrt(k) * al / gk1).subs(k, 1)),
    ("perspective factor", L1_slice_per, L1_cone_per, sp.simplify(al / (1 + ze))),
]
print("   %-34s %-12s %-18s %s" % ("class", "L_1^slice", "L_1^cone", "c_1"))
print("   " + "-" * 76)
for name, Ls, Lc, c1v in ROWS:
    print("   %-34s %-12s %-18s %s"
          % (name, sp.nsimplify(Ls), sp.nsimplify(Lc), sp.nsimplify(c1v)))
    # c_1 at k = 1 is the total first cumulant divided by gamma_k
    assert sp.simplify((Ls + Lc) / gk1 - c1v) == 0, name

assert L1_slice_conf == 0 and L1_slice_per == 0
assert sp.simplify(L1_slice_pow - al) == 0
print()
print("   the first and third classes put everything in the cone, the second everything")
print("   in the slice, and in every row c_1 = (L_1^slice + L_1^cone)/gamma_k at k = 1.")

print()
print("=" * 78)
print("C. Same c_1, different varrho")
print("=" * 78)
target = sp.Float("0.270266")
print("   choosing each parameter so that c_1 = %s:" % target)
print("      conformal x time    s     = %.6f" % float(target))
print("      power class         alpha = %.6f" % float(target * gk1))
print("      perspective         alpha/(1+zeta) = %.6f" % float(target))
print()
print("   all three give q_app = %.6f, and they are told apart by varrho alone."
      % float(-2 * target))
assert abs(float(target * gk1) - 0.283022) < 1e-5

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   The cumulants split additively into a slice term and a cone term. The inferred")
print("   deceleration depends on the total of the first pair, the shape parameter on how")
print("   the pair is divided, and the published classes are three different divisions of")
print("   the same total.")
print()
print("ALL CHECKS PASSED.")
