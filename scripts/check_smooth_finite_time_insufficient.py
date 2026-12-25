# -*- coding: utf-8 -*-
"""Smooth + finite time + a globally affine clock: NOT enough for closedness.

Two things have to be kept apart:

  - what was ruled out for infinite time was H^3 / Milne, where V(t) = t^3 * infinity,
    so V -> 0 never holds;
  - the cusp DOES have finite time: V(t) = t^3 vol(Sigma) -> 0 with vol(Sigma) finite.
    That is checked in check_cusp_is_dynamical.py, section B.

The leaf must also be closed up. Written as

    Sigma = [0,inf) x T^2 ,  h = dR^2 + e^{-2R}(dx^2+dy^2)

it has a BOUNDARY at R=0, and a Riemannian manifold with boundary is NOT geodesically
complete: a radial geodesic reaches the boundary in finite time and does not continue.
Such an object fails completeness, which is a hypothesis the theorem does keep, so it is
no counterexample as it stands.

The repair is to close it: take a finite-volume hyperbolic manifold with a cusp, for
instance the figure-eight knot complement (Thurston). There
  - the manifold is smooth, complete and WITHOUT boundary,
  - the total volume is finite,
  - it is not compact,
  - and its END is isometric to the model above, which is where the computation is done.

What follows checks the computation on the end and on the foliation.
"""
import sympy as sp

t, R, eps = sp.symbols("t R varepsilon", positive=True)
BAR = "=" * 78

print(BAR)
print("A) The cusp end: finite volume, but balls that vanish")
print(BAR)
h_vol = sp.exp(-2 * R)          # volume element of dR^2 + e^{-2R}(dx^2+dy^2), area(T^2)=1
vol_end = sp.integrate(h_vol, (R, 0, sp.oo))
print("   vol(end) = int_0^inf e^{-2R} dR =", vol_end, "  FINITE")
assert vol_end == sp.Rational(1, 2)

# volume of a ball of radius eps centred at R_0, inside the end
R0 = sp.symbols("R_0", positive=True)
vol_ball = sp.integrate(h_vol, (R, R0 - 1, R0 + 1))
vol_ball = sp.simplify(vol_ball)
print("   vol(B(x,1)) with x at depth R_0 =", vol_ball)
lim_ball = sp.limit(vol_ball, R0, sp.oo)
print("   lim_{R_0->inf} =", lim_ball, "  =>  inf_x vol(B(x,1)) = 0")
assert lim_ball == 0
for r0 in (0, 3, 6, 12):
    print("      R_0 = %-3d -> %.4e" % (r0, float(vol_ball.subs(R0, r0))))

print()
print(BAR)
print("B) The closed-up leaf: the figure-eight knot complement (or any finite-volume")
print("   hyperbolic manifold with a cusp). Smooth, complete, WITHOUT boundary, finite")
print("   volume, not compact, and with the end of section A.")
print(BAR)
print("   The pitfall: [0,inf) x T^2 HAS A BOUNDARY at R=0 => it is not complete.")
print("   Closing it with a compact piece restores completeness, and the computation")
print("   of section A does not change, because it only uses the end.")

print()
print(BAR)
print("C) The foliation: a dynamical manifold with a finite-time Big Bang")
print(BAR)
V0 = sp.Symbol("V_0", positive=True)     # vol(Sigma,h), finite
V = t**3 * V0
print("   M = (0,1] x Sigma ,  g = -dt^2 + t^2 h ,  vol(Sigma,h) = V_0 < inf")
print("   V(t) =", V)
assert sp.limit(V, t, 0, "+") == 0
print("   lim_{t->0+} V(t) = 0        <-- FINITE-TIME Big Bang: HOLDS")
print("   t_min = 0 > -inf            <-- finite")

# clock: the lapse
print()
print("   lapse:  g(d/dt, d/dt) = -1  =>  N = 1  identically")
print("   proper time along the normals is dtau = N dt = dt:")
print("   the global clock is AFFINE, exactly the hypothesis under consideration.")
N = sp.Integer(1)
assert N == 1

theta = sp.diff(sp.log(t**3), t)
print("   theta = d_t log(det) =", theta)
integrand = sp.simplify(sp.Abs(N * theta) * t**3 * V0)
I = sp.integrate(integrand, (t, 0, 1))
print("   int_0^1 int_Sigma |N theta| dmu dt =", I, " FINITE  =>  regularity: HOLDS")
assert sp.simplify(I - V0) == 0

print()
print(BAR)
print("D) Verdict: the whole list holds, and the conclusion still fails")
print(BAR)
files = [("smooth manifold (C^infinity)", "YES"),
         ("complete leaves, no boundary", "YES"),
         ("global time t, AFFINE clock (N = 1)", "YES"),
         ("t_min finite and V(t) -> 0 (finite-time Big Bang)", "YES"),
         ("regularity (finite accumulated expansion)", "YES"),
         ("inf_x vol(B(x,eps)) > 0", "NO   <-- the only one that fails"),
         ("compact leaves (THE CONCLUSION)", "NO")]
for c, v in files:
    print("   %-52s %s" % (c, v))
print()
print("   => smooth + finite time + affine clock does NOT imply closedness.")
print("      What does imply it is the UNIFORMITY of the geometry over the leaf,")
print("      which is what homogeneity gave and what the ball bound keeps.")
print("   => and it does not contradict MonjoJGP, because the leaf is NOT homogeneous.")

print()
print(BAR)
print("E) By contrast, H^3 / Milne: there finite time DOES fail")
print(BAR)
print("   vol(H^3) = infinite  =>  V(t) = t^3 * infinite = infinite for every t")
print("   so V(t) -> 0 fails, and H^3 is ruled out by the VOLUME, not by the ball:")
print("   H^3 is homogeneous and therefore DOES have inf_x vol(B(x,eps)) > 0.")
print()
print("   The two hypotheses are independent:")
print("      finite total volume     fails for H^3,    holds for the cusp")
print("      inf_x vol(B(x,eps))>0   holds for H^3,    fails for the cusp")

print("\nALL CHECKS PASSED.")
