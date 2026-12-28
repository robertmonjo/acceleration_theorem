# -*- coding: utf-8 -*-
"""Where t'(0) = -nu t_0 comes from, as used for the perspective factor of cor:mechanisms.

Along the past light cone d log t = -dr' at the observer (eq:nullslope), so dt = -t_0 dr' there,
and r' = nu sin gamma' gives dr'/dgamma' = nu.  Hence t'(0) = -nu t_0, which is
d_gamma' tau|_0 = -nu tau_0 of Proposition prop:timeterm.  The shortcut dt = -dr' would give
t'(0) = -nu instead, without the t_0.  The radial null equation is the one written just before
eq:nullslope.
"""
import sympy as sp

t, r, g, k, z, t0 = sp.symbols("t r gamma k zeta t_0", positive=True)
nu = 1 / sp.sqrt(k)

b = sp.sqrt(1 - k * r**2)
g00 = 1 + 2 * (b - 1) / k

print("=" * 76)
print("A) radial null curve:  g00 - (2r'/b) y - y^2/b^2 = 0 ,  y := t dr'/dt")
print("=" * 76)
y = sp.symbols("y")
roots = sp.solve(sp.Eq(g00 - 2 * r / b * y - y**2 / b**2, 0), y)
print("  roots:", [sp.simplify(rr) for rr in roots])
y_in = [rr for rr in roots if sp.simplify(sp.limit(rr, r, 0)) < 0]
assert len(y_in) == 1, "there must be exactly one ingoing root"
y_minus = sp.simplify(y_in[0])
print("  the ingoing one, y_- =", y_minus)
y_at_0 = sp.simplify(sp.limit(y_minus, r, 0))
print("  y_-(0) =", y_at_0)
assert y_at_0 == -1
print("  => at the observer  t dr'/dt = -1 ,  that is  dt/dr' = -t .")

print("\n" + "=" * 76)
print("B) So at the observer (t = t_0):")
print("=" * 76)
print("   dt/dr'|_0 = -t_0        <-- NOT -1")
print("   dr'/dgamma' = nu        (r' = nu sin gamma')")
dr_dg = sp.diff(nu * sp.sin(g), g).subs(g, 0)
print("   checked: d(nu sin gamma')/dgamma'|_0 =", dr_dg)
assert sp.simplify(dr_dg - nu) == 0
print("   t'(0) = (dt/dr')(dr'/dgamma') = (-t_0)(nu) = -nu t_0")

print("\n" + "=" * 76)
print("C) The shortcut 'dt = -dr'' loses the factor t_0:")
print("=" * 76)
print("   if dt = -dr'  =>  t'(0) = -nu          (the t_0 is missing)")
print("   the null condition is  t dr' = -dt , or equivalently  d log t = -dr'")
print("   which at the observer reads  dt = -t_0 dr' .")

print("\n" + "=" * 76)
print("D) With t'(0) = -nu t_0, Delta'(0) is dimensionless")
print("=" * 76)
D = (1 + z) / (t / t0 * sp.cos(g) + z)
dDdt = sp.simplify(sp.diff(D, t).subs({g: 0, t: t0}))
print("   d_t Delta|_obs =", dDdt, "   [ = -1/(t_0(1+zeta)) ]")
assert sp.simplify(dDdt + 1 / (t0 * (1 + z))) == 0
prod = sp.simplify((-nu * t0) * dDdt)
print("   t'(0) d_t Delta = (-nu t_0)(%s) = %s" % (dDdt, prod))
assert sp.simplify(prod - nu / (1 + z)) == 0
print("   => Delta'(0) = nu/(1+zeta) .  The t_0 in t'(0) cancels the 1/t_0 in d_t Delta.")

print("\n   With t'(0) = -nu one would get instead:")
mal = sp.simplify((-nu) * dDdt)
print("   t'(0) d_t Delta =", mal, "  = nu/(t_0(1+zeta)) , which equals nu/(1+zeta) only if t_0=1")
assert sp.simplify(mal - nu / (t0 * (1 + z))) == 0

print("\n" + "=" * 76)
print("CONCLUSION: t'(0) = -nu t_0 and Delta'(0) = nu/(1+zeta).")
print("The null condition is dt = -t dr', not dt = -dr', and at the observer it")
print("gives dt = -t_0 dr'. That is where the t_0 comes from.")
print("=" * 76)
