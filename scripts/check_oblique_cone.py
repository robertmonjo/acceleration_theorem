# -*- coding: utf-8 -*-
"""Intrinsic roundness of the slices does not by itself give the cone of Proposition prop:cone.

The hypersurface |y - t w| = nu t has slices that are round three-spheres of radius nu t and
comoving lines y = t (w + nu n) that are straight, so it meets every intrinsic hypothesis of the
general theorem. It is not the cone |y| = nu t unless w = 0. The comoving lines are causal for every
n exactly when |w| <= 1 - nu, so at k = 1 (nu = 1) the tilt is forced to vanish, while for k > 1 it
is not; there it is the radial form of the comoving observers, y = R(t) n_0, that excludes it.
"""
import sympy as sp

t, nu, wm = sp.symbols("t nu w", positive=True)
chi, th, ph = sp.symbols("chi theta phi")
n = sp.Matrix([sp.cos(chi), sp.sin(chi) * sp.cos(th), sp.sin(chi) * sp.sin(th) * sp.cos(ph),
               sp.sin(chi) * sp.sin(th) * sp.sin(ph)])
w = sp.Matrix([wm, 0, 0, 0])
q = [t, chi, th, ph]
X = [t] + list(t * (w + nu * n))
eta = sp.diag(1, -1, -1, -1, -1)
J = sp.Matrix([[sp.diff(X[a], q[i]) for i in range(4)] for a in range(5)])
G = (J.T * eta * J).applyfunc(sp.simplify)

print("A. the slices of the tilted cone are round three-spheres of radius nu t")
round3 = sp.diag(1, sp.sin(chi) ** 2, sp.sin(chi) ** 2 * sp.sin(th) ** 2)
assert sp.simplify(G[1:, 1:] + nu ** 2 * t ** 2 * round3) == sp.zeros(3, 3)
print("   spatial block = -(nu t)^2 dOmega_3^2 : yes")

print("\nB. but the cone is tilted: the lapse depends on the direction unless w = 0")
lapse = sp.factor(G[0, 0])
print("   g_tt =", lapse)
assert sp.diff(lapse, chi) != 0

print("\nC. causality of all comoving lines: |w + nu n| <= 1 for every n, i.e. w <= 1 - nu")
print("   k = 1 (nu = 1): w <= 0, so w = 0 is forced")
nv, wv = sp.Rational(1, 2), sp.Rational(1, 4)
vals = [float(lapse.subs({nu: nv, wm: wv, chi: c})) for c in (0, sp.pi / 2, sp.pi)]
print("   k > 1, e.g. nu = 1/2, w = 1/4: lapse at chi = 0, pi/2, pi =", vals, "-> causal and tilted")
assert all(v >= 0 for v in vals) and len(set(round(v, 9) for v in vals)) > 1

print("\nCONCLUSION: for k > 1 the cone of Proposition prop:cone needs the radial comoving observers")
print("of the definition; at k = 1 causality supplies it.")
print("\nALL CHECKS PASSED.")
