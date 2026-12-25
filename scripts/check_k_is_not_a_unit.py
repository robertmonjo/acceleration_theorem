# -*- coding: utf-8 -*-
"""The cone parameter k is a dimensionless invariant, not a choice of units.

FLRW writes k in {+1, 0, -1} because a rescaling of the radial coordinate moves the magnitude of
the spatial curvature into the amplitude of the scale factor; only the sign of k survives, and
the physical number is K/H^2 = k/(a H)^2 = -Omega_K. On the cone |y| = nu t the scale factor is
nu t, fixed by the affine clock and by the ambient metric with c = 1, so that freedom is already
spent and the magnitude stays visible: K/H^2 = 1/nu^2 = k. The paper's k = 1 is therefore not the
FLRW k = +1; it is Omega_K = -1 of the ambient slices, the null cone.

Part A checks the FLRW rescaling and the invariance of K/H^2. Part B computes K/H^2 for a closed
FLRW with linear expansion and for the cone. Part C checks that the ambient dilation, the only
rescaling that keeps the Minkowski metric up to a constant factor, leaves nu unchanged.
"""
import sympy as sp

t, lam, kn = sp.symbols("t lambda k", positive=True)
rt = sp.Symbol("rt", positive=True)
a = sp.Function("a")(t)

print("=" * 78)
print("A. FLRW: r = lam rt, a_old = a/lam, k_old = k/lam^2 leaves the metric unchanged")
print("=" * 78)
a_old, k_old, r_old = a / lam, kn / lam ** 2, lam * rt
grr = sp.simplify(a_old ** 2 * lam ** 2 / (1 - k_old * r_old ** 2) - a ** 2 / (1 - kn * rt ** 2))
gom = sp.simplify(a_old ** 2 * r_old ** 2 - a ** 2 * rt ** 2)
H = lambda A: sp.diff(A, t) / A
KH = sp.simplify(k_old / (a_old * H(a_old)) ** 2 - kn / (a * H(a)) ** 2)
print("   dr^2 term invariant      :", grr == 0)
print("   dOmega^2 term invariant  :", gom == 0)
print("   K/H^2 = k/(aH)^2 invariant:", KH == 0)
print("   k alone rescales by      :", sp.simplify(kn / k_old), " -> only its sign is meaningful")
assert grr == 0 and gom == 0 and KH == 0

print()
print("=" * 78)
print("B. curvature in Hubble units")
print("=" * 78)
adot, nu = sp.symbols("adot nu", positive=True)
flrw = sp.simplify((1 / (adot * t) ** 2) / (1 / t) ** 2)
cone = sp.simplify((1 / (nu * t) ** 2) / (1 / t) ** 2)
print("   closed FLRW, a = adot t, k_FLRW = +1 : K/H^2 =", flrw, " = -Omega_K")
print("   cone |y| = nu t                      : K/H^2 =", cone, " = k = nu^-2")
assert sp.simplify(cone - 1 / nu ** 2) == 0
print("   dictionary: k_paper = 1/adot^2 = -Omega_K of the ambient slices")

print()
print("=" * 78)
print("C. the ambient dilation keeps nu")
print("=" * 78)
T, Y = sp.symbols("T Y", positive=True)
cone_eq = Y - nu * T
dil = sp.simplify(cone_eq.subs({T: lam * T, Y: lam * Y}) / lam)
print("   |y| - nu t under (t,y) -> lam (t,y), divided by lam:", dil)
assert sp.simplify(dil - cone_eq) == 0
print("   a rescaling of t alone or y alone is not an ambient isometry, so nu, and k,")
print("   cannot be changed by units.")

print()
print("CONCLUSION: k = K/H^2 of the ambient slices; FLRW's k = +1 is only a sign, while")
print("the paper's k = 1 is the value Omega_K = -1, the null cone.")
print("\nALL CHECKS PASSED.")
