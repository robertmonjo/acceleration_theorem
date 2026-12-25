# -*- coding: utf-8 -*-
"""The most general projection factor compatible with conformality, and whether the
perspective family of the corpus belongs to it."""
import sympy as sp

g, t, t0, zeta, al, C = sp.symbols("gamma t t_0 zeta alpha C", positive=True)
Lam = sp.Function("Lambda", positive=True)

print("=" * 78)
print("A. Solving conformality with the time left free")
print("=" * 78)
print("   slice at time t: sphere of radius R(t) = nu t, metric R^2(dg^2 + sin^2 g dOm^2)")
print("   image: drho^2 + rho^2 dOm^2.  Conformal  <=>  rho'(g)/R = rho/(R sin g)")
print("   the radius cancels, so the condition does not see t at all:")
print()
rho = C * sp.tan(g / 2)
res = sp.simplify(sp.diff(rho, g) - rho / sp.sin(g))
print("   residual of rho = C tan(g/2):", res)
assert res == 0
print()
print("   the constant of integration is therefore an arbitrary FUNCTION OF TIME:")
print("       rho(t,g) = Lambda(t) * 2 tan(g/2)")
print()
print("   as a projection factor, u = g Delta^alpha = rho:")
print("       Delta(t,g)^alpha = Lambda(t) * tan(g/2)/(g/2),   Lambda(t_0) = 1")
print()
print("   CONFORMALITY SEPARATES THE VARIABLES: the angular profile is fixed, with no")
print("   freedom at all, and every remaining degree of freedom is one function of time.")

print()
print("=" * 78)
print("B. What that leaves of the jet")
print("=" * 78)
l1, l2 = sp.symbols("lambda_1 lambda_2")
Lseries = 1 + l1 * g + l2 * g**2                     # Lambda(t(gamma)) along the cone
u = 2 * Lseries * sp.tan(g / 2)
ser = sp.series(u, g, 0, 4).removeO().expand()
c1 = sp.simplify(ser.coeff(g, 2))
c2 = sp.simplify(ser.coeff(g, 3))
print("   u = 2 Lambda(t(g)) tan(g/2) = %s" % sp.nsimplify(ser))
print("   c_1 = %s        <- only the time dependence" % c1)
print("   c_2 = %s   <- curvature 1/12 plus the time dependence" % c2)
assert sp.simplify(c1 - l1) == 0
assert sp.simplify(c2 - (l2 + sp.Rational(1, 12))) == 0
print()
print("   on a slice Lambda is constant, so c_1 = 0, as before; and the 1/12 is K/12 at")
print("   unit curvature, the cubic coefficient of the conformal chart.")

print()
print("=" * 78)
print("C. Is the perspective factor of the corpus conformal?")
print("=" * 78)
Delta = (1 + zeta) / (sp.cos(g) + zeta)              # on the slice t = t_0
u_p = g * Delta**al
u_c = 2 * sp.tan(g / 2)
print("   perspective, on the slice:  u = g [(1+zeta)/(cos g + zeta)]^alpha")
print("   conformal:                  u = 2 tan(g/2)")
print()
# match the pole: zeta = 1 puts it at the antipode, where both diverge
print("   at zeta = 1 both diverge at g -> pi; matching the order of the pole:")
print("      perspective ~ (pi-g)^(-2 alpha),  conformal ~ (pi-g)^(-1)  =>  alpha = 1/2")
u_half = sp.simplify(u_p.subs({zeta: 1, al: sp.Rational(1, 2)}))
print("   so the only candidate is  u = %s" % u_half)
ratio = sp.simplify(u_half / u_c)
print("   ratio to the conformal chart: %s" % sp.simplify(sp.trigsimp(ratio)))
print("   limit at the observer: %s" % sp.limit(ratio, g, 0))
assert sp.simplify(sp.limit(ratio, g, 0) - 1) == 0
print("   but the ratio is not constant:")
for gv in [sp.Rational(1, 2), 1, sp.Rational(3, 2), 2]:
    print("      g = %-4s ratio = %.6f" % (gv, float(ratio.subs(g, gv))))
assert abs(float(ratio.subs(g, 1)) - 1) > 1e-3

print()
print("   so NO member of the perspective family is the conformal chart. The two agree")
print("   to second order and part at the third:")
for name, expr in [("conformal     ", u_c),
                   ("perspective   ", u_half)]:
    s3 = sp.simplify(sp.series(expr, g, 0, 4).removeO().expand())
    print("      %s u = %s" % (name, sp.nsimplify(s3)))
cc = sp.Rational(1, 12)
cp = sp.simplify(sp.series(u_half, g, 0, 4).removeO().coeff(g, 3))
print()
print("   cubic coefficient: conformal %s, perspective %s" % (cc, cp))
assert cp != cc
print("   both have c_1 = 0 on the slice, so the SIGN statements are untouched;")
print("   they differ at c_2, which is where varrho and the numbers live.")

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   Most general conformal projection factor:")
print()
print("       Delta(t,gamma)^alpha = Lambda(t) * tan(gamma/2)/(gamma/2),  Lambda(t_0)=1")
print()
print("   one free function of time, no angular freedom. And the perspective family of")
print("   the corpus is NOT inside it: it agrees to second order and differs at the")
print("   cubic coefficient (1/8 against 1/12 at the antipodal pole).")
print()
print("ALL CHECKS PASSED.")
