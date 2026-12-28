# -*- coding: utf-8 -*-
"""Where the inferred deceleration comes from once the angular profile is fixed.

For the conformal chart, and for that chart alone, the variables separate: its angular profile is determined and all
the remaining freedom of a projection factor is one function of time, `Lambda(t)`. This script
reads off what that leaves.

Part A derives the law. With `m := (d log Lambda / d log t)` at the observer and the manuscript's
null condition `d log t / d gamma' = -1/sqrt k`, the quadratic coefficient is `c_1 = -m` and

    q_app = 2 m ,

independent of `k` and of the curvature of the slice: the angular profile contributes nothing.
Apparent acceleration therefore requires `m < 0`, a normalisation that decreases with cosmic
time, equivalently one that grows as the observer looks back.

Part B takes the power law `Lambda = (t/t_0)^(-alpha)`, which gives `c_1 = alpha` exactly. Two
things recommend it. It is the only choice with no preferred time scale, since constancy of the
logarithmic derivative is the equation of a power law, and it is an eigenfunction of the
homothety `t d_t` that generates the cone, so rescaling cosmic time only multiplies it by a
constant that the normalisation absorbs.

Part C separates it from the angular power class of the corpus, with which it is easily
confused: both carry an exponent called alpha, but one acts on the angle and the other on time,
and their quadratic coefficients differ by `sqrt k / gamma_k`, which is 0.9549 at `k=1`.

Part D records which member of the perspective family best osculates the conformal chart. Two
free parameters match two Taylor coefficients, which is parameter counting and not a
coincidence; the resulting member is nonetheless worth naming because its numbers are exact and
far from every determination in the table.
"""
import sympy as sp
from constants import OM_APP, OM_DESI_BAO, OM_PANTHEON

t, t0, al, m = sp.symbols("t t_0 alpha m", positive=True)
k, lam, g = sp.symbols("k lambda gamma", positive=True)
zeta = sp.Symbol("zeta", positive=True)

print("=" * 78)
print("A. q_app is twice the time elasticity of the normalisation")
print("=" * 78)
nu = 1 / sp.sqrt(k)
print("   null condition of the manuscript: d log t / d gamma'|_0 = -nu = -1/sqrt k")
print("   (check_tprime_null_condition.py)")
print()
msym = sp.Symbol("m", real=True)
lam1 = -msym * nu
c1_d = sp.simplify(sp.sqrt(k) * lam1)
q = sp.simplify(-2 * c1_d)
print("   lambda_1 = d log Lambda / d gamma'|_0 = %s" % lam1)
print("   c_1      = sqrt k * lambda_1          = %s" % c1_d)
print("   q_app    = -2 c_1                     = %s" % q)
assert sp.simplify(q - 2 * msym) == 0
print()
print("   so q_app = 2 m, with no k and no curvature in it.")
print()
print("   %-32s %-10s %s" % ("choice of Lambda", "m", "q_app"))
print("   " + "-" * 58)
for name, mv in [("t/t_0", 1), ("1  (on a slice)", 0),
                 ("(t/t_0)^(-1/2)", sp.Rational(-1, 2)),
                 ("(t/t_0)^(-0.270266)", sp.Float("-0.270266")),
                 ("t_0/t", -1)]:
    print("   %-32s %-10s %s" % (name, mv, sp.nsimplify(2 * mv)))
print()
print("   acceleration needs m < 0, and that is the physical direction: a slice at")
print("   time t has radius nu t and is smaller the further back it lies, so carrying")
print("   it onto a plane calibrated today magnifies it the more. The scale is")
print("   therefore Lambda = (t_0/t)^s with s > 0, giving m = -s and q_app = -2s < 0:")
print("   the sign is derived, and only the size of s is free. The opposite choice")
print("   Lambda = (t/t_0)^s would shrink what is already small, and is not an option.")

print()
print("=" * 78)
print("B. The power law, and why it is the choice without a preferred time")
print("=" * 78)
L = (t / t0) ** (-al)
mm = sp.simplify(sp.diff(sp.log(L), t) * t)
print("   Lambda = (t/t_0)^(-alpha)   ->   m = %s,  c_1 = %s,  q_app = %s"
      % (mm, sp.simplify(-mm), sp.simplify(2 * mm)))
assert sp.simplify(-mm - al) == 0

scaled = sp.simplify(L.subs(t, lam * t) / L)
print()
print("   under the homothety t -> lambda t:  Lambda(lambda t)/Lambda(t) = %s" % scaled)
assert sp.simplify(sp.diff(scaled, t)) == 0
print("   constant in t, so Lambda is an eigenfunction of the homothety t d_t that")
print("   generates the cone, and the factor is absorbed by the normalisation.")

f = sp.Function("f", positive=True)
sol = sp.dsolve(sp.Eq(sp.Derivative(sp.log(f(t)), t) * t, -al), f(t))
print("   and it is the only one: d log Lambda / d log t = const integrates to %s" % sol.rhs)

gk1 = sp.acos(sp.Rational(1, 2))
c1crit = sp.Rational(1, 9) + 1 / (6 * gk1)
print()
print("   at k = 1, gamma_k = pi/3 and the critical coefficient of the manuscript is")
print("   c_1* = 1/9 + 1/(6 gamma_k) = %.6f, so alpha = %.6f returns q_app = %.6f"
      % (float(c1crit), float(c1crit), float(-2 * c1crit)))
assert abs(float(c1crit) - 0.270266) < 1e-6

print()
print("=" * 78)
print("C. Not the angular power class, though both are called alpha")
print("=" * 78)
gk = sp.Symbol("gamma_k", positive=True)
u_ang = g * (1 - g / gk) ** (-al)
a2 = sp.simplify(sp.expand(sp.series(u_ang, g, 0, 3).removeO()).coeff(g, 2))
c1_ang = sp.simplify(sp.sqrt(k) * a2)
print("   angular, (1-gamma/gamma_k)^(-alpha):  a_2 = %s,  c_1 = %s" % (a2, c1_ang))
print("   temporal, (t/t_0)^(-alpha):           a_2 = 0,  c_1 = %s" % al)
ratio = sp.simplify((c1_ang / al).subs({k: 1, gk: gk1}))
print("   ratio at k = 1: sqrt k/gamma_k = %.6f, a %.1f per cent difference"
      % (float(ratio), abs(float(ratio) - 1) * 100))
assert abs(float(ratio) - 1) > 0.04
print()
print("   note also that the angular class has a_2 != 0: its factor is not even, so it")
print("   is not angle-preserving to first order, while the temporal one is.")

print()
print("=" * 78)
print("D. The perspective member that best osculates the conformal chart")
print("=" * 78)
P_persp = ((1 + zeta) / (sp.cos(g) + zeta)) ** al
P_conf = sp.tan(g / 2) / (g / 2)
sp_ = sp.series(P_persp, g, 0, 7).removeO().expand()
sc_ = sp.series(P_conf, g, 0, 7).removeO().expand()
al_sol = sp.solve(sp.Eq(sp.simplify(sp_.coeff(g, 2)), sp.simplify(sc_.coeff(g, 2))), al)[0]
res4 = sp.simplify(sp_.coeff(g, 4).subs(al, al_sol) - sc_.coeff(g, 4))
z_sol = [x for x in sp.solve(sp.Eq(res4, 0), zeta) if x.is_real and x > -1][0]
a_sol = sp.simplify(al_sol.subs(zeta, z_sol))
print("   matching the quadratic and quartic coefficients gives zeta = %s, alpha = %s"
      % (z_sol, a_sol))
print("   two parameters against two coefficients: this is counting, not coincidence.")
c1m = sp.simplify(a_sol / (1 + z_sol))
qm = sp.simplify(-2 * c1m)
Om = sp.simplify(2 * (1 + qm) / 3)
print("   that member has c_1 = %s, q_app = %s, Omega_m = %s = %.4f"
      % (c1m, qm, Om, float(Om)))
assert c1m == sp.Rational(1, 6) and Om == sp.Rational(4, 9)

P6 = sp.simplify(sp_.coeff(g, 6).subs({al: a_sol, zeta: z_sol}) - sc_.coeff(g, 6))
print("   the agreement stops at the sixth order, residual %s" % sp.nsimplify(P6))
assert P6 != 0
print()
print(f"   Omega_m = 4/9 = 0.4444 against {OM_APP:.4f} for the power class and {OM_DESI_BAO:.4f} to")
print(f"   {OM_PANTHEON:.4f} for the determinations: the most nearly conformal member of the")
print("   family is the one furthest from every measurement.")

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   Once the angular profile is fixed, q_app = 2 m with m the time elasticity of")
print("   the normalisation, free of k and of curvature. The power law is the only")
print("   scale-free choice and an eigenfunction of the cone's homothety, and it gives")
print("   c_1 = alpha exactly; it is not the angular power class, from which it differs")
print("   by sqrt k/gamma_k. The number is therefore not predicted by conformality but")
print("   carried, from the shape of the chart to the time dependence of its scale.")
print()
print("ALL CHECKS PASSED.")
