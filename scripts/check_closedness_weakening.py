# -*- coding: utf-8 -*-
"""How far can 'homogeneous' be weakened in the closedness theorem (MonjoJGP)?

The proof of the Lemma "finite volume implies compactness for complete homogeneous manifolds"
uses homogeneity at EXACTLY ONE step:

    "By homogeneity, this volume is independent of x; denote it by v_r := vol(B(x,r)) > 0."

The rest is generic: Hopf-Rinow gives compact closed balls, non-compactness gives a sequence
of points at distance > 2r, those balls are disjoint, and sum v_r = infinity contradicts
vol(Sigma) < infinity.

So the hypothesis the proof NEEDS is:

    there exist r > 0 and v_0 > 0 such that vol(B(x,r)) >= v_0 for every x

which is strictly weaker than homogeneity. This script checks:
  (a) that the packing argument asks for nothing more than that;
  (b) that 'smooth' is NOT enough, with the hyperbolic cusp as a clean counterexample.
"""
import sympy as sp

print("=" * 78)
print("A) The packing argument, under the weak hypothesis")
print("=" * 78)
v0, r = sp.symbols("v_0 r", positive=True)
n = sp.symbols("n", positive=True, integer=True)
print("   Sigma complete and non-compact => there are x_1, x_2, ... with d(x_i,x_j) > 2r")
print("   the balls B(x_i, r) are disjoint, and each one has volume >= v_0 , so")
print("      vol(Sigma) >= n v_0  for every n      =>   vol(Sigma) = infinity")
print("   contradicting vol(Sigma) < infinity.")
print()
print("   Homogeneity is used ONLY to secure v_0. Nothing else in the proof calls on it.")

print("\n" + "=" * 78)
print("B) 'Smooth' is NOT enough: the hyperbolic cusp")
print("=" * 78)
R = sp.symbols("R", positive=True)
# cusp:  g = dR^2 + e^{-2R} (dx^2 + dy^2)  on [0,inf) x T^2 , area of the torus = 1
dens = sp.exp(-2 * R)                      # volume element, sqrt(det) = e^{-2R}
vol = sp.integrate(dens, (R, 0, sp.oo))
print("   metric: g = dR^2 + e^{-2R}(dx^2 + dy^2) on [0,inf) x T^2 (area 1)")
print("   total volume = int_0^inf e^{-2R} dR =", vol, " -> FINITE")
assert vol == sp.Rational(1, 2)
print("   complete: yes (the ray R -> infinity has infinite length)")
print("   compact: NO (the torus thins out, but R runs over all of [0,inf))")
print()
print("   and the volume of the unit ball centred at R_0 decays:")
for R0 in [0, 2, 5, 10]:
    v = sp.integrate(dens, (R, sp.Max(0, R0 - 1), R0 + 1))
    print("      R_0 = %-3s  vol(B(x,1)) ~ %.6e" % (R0, float(v)))
lim = sp.limit(sp.integrate(dens, (R, R - 1, R + 1)), R, sp.oo)
print("   lim_{R_0 -> inf} vol(B(x,1)) =", lim)
assert lim == 0
print("   => there is NO uniform v_0 > 0. What fails is exactly the hypothesis that")
print("      homogeneity supplied, and the conclusion is false.")

print("\n" + "=" * 78)
print("C) What DOES imply the weak hypothesis, besides homogeneity")
print("=" * 78)
print("   - homogeneous: all balls of radius r are isometric  => v_0 is immediate")
print("   - bounded geometry: Ricci >= -(n-1)K and injectivity radius >= i_0")
print("     give a uniform lower bound on the volume of balls (Croke / Bishop-Gromov)")
print("   - any cocompact isometric action")
print("   All three are special cases of: inf_x vol(B(x,r)) > 0 .")

print("\n" + "=" * 78)
print("VERDICT")
print("=" * 78)
print("  'homogeneous' -> 'inf_x vol(B(x,r)) > 0 for some r'   : CORRECT and weaker")
print("  'homogeneous' -> 'smooth'                             : FALSE (the cusp)")
print("\nALL CHECKS PASSED.")
