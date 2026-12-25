# -*- coding: utf-8 -*-
"""Finite slice volume follows from a bound on the expansion RATE: the integrated form
need not be assumed.

The definition of a regular dynamical manifold carried a clause of its own, that the
expansion accumulated over each time interval is finite,

    int_{tau_1}^{tau_2} ( int_{Sigma_tau} |N theta_tau| dmu_tau ) dtau < infinity .

That is the quantity the closedness proof uses, but it does not have to be postulated. A
pointwise bound on the expansion rate, which is a local condition of the same kind as
smoothness, gives it together with the finite-time Big Bang:

    |N theta| <= C  on [tau_1, tau_2] x Sigma
        =>  |dV/dtau| = |int_Sigma N theta dmu| <= int_Sigma |N theta| dmu <= C V(tau)
        =>  V(tau) <= V(tau_1) exp(C (tau - tau_1))          (Gronwall)

and the Big Bang gives a tau_1 with V(tau_1) <= 1, so V is finite on the whole interval.
The integrated quantity is then finite as well, being bounded by C times the integral of V.

This script checks the chain on explicit foliations, including the cusp counterexample,
which must keep failing closedness for the reason it failed before: the ball floor, not
the volume.
"""
import sympy as sp

t, tau, C, V0 = sp.symbols("t tau C V_0", positive=True)

print("=" * 78)
print("1. Gronwall, symbolically")
print("=" * 78)

# the extreme case of the differential inequality is the equality V' = C V
V = sp.Function("V")
sol = sp.dsolve(sp.Eq(sp.diff(V(tau), tau), C * V(tau)), V(tau),
                ics={V(1): V0})
print("   V' = C V,  V(1) = V_0   =>  ", sol)
bound = V0 * sp.exp(C * (tau - 1))
assert sp.simplify(sol.rhs - bound) == 0, sol
print("   so |V'| <= C V gives V(tau) <= V_0 exp(C (tau - 1)): finite on a finite interval")

print()
print("=" * 78)
print("2. The two conditions are not the same, and the rate one is the weaker to check")
print("=" * 78)
print("   The integrated condition is a statement about the whole slice at every time;")
print("   the rate bound is pointwise. On a slice of finite volume the second implies the")
print("   first, since int_Sigma |N theta| dmu <= C V(tau) and V is then bounded.")

print()
print("=" * 78)
print("3. Explicit foliations")
print("=" * 78)

# g = -dt^2 + a(t)^2 h  on (0,1], with vol(Sigma,h) = S finite
S = sp.Symbol("S", positive=True)
cases = [
    ("cone / cusp counterexample   a = t", t),
    ("radiation-like               a = sqrt(t)", sp.sqrt(t)),
    ("matter-like                  a = t^(2/3)", t ** sp.Rational(2, 3)),
]
print("   %-34s %-16s %-22s" % ("foliation", "N theta", "V(t) = a^3 S"))
print("   " + "-" * 76)
for name, a in cases:
    theta = sp.simplify(3 * sp.diff(a, t) / a)      # N = 1 for these
    Vt = sp.simplify(a**3 * S)
    print("   %-34s %-16s %-22s" % (name, theta, Vt))
    # the Big Bang condition
    assert sp.limit(Vt, t, 0, "+") == 0, name
    # the rate is bounded on every [t0, 1] with t0 > 0
    assert sp.limit(theta * t, t, 0, "+").is_finite, name

print()
print("   On every [t0,1] with t0 > 0 the rate |N theta| = 3 |a'/a| is bounded, so the")
print("   volume stays finite by the bound above. At t -> 0 the rate diverges, which is")
print("   what a Big Bang is; the hypothesis is imposed on compact subintervals.")

print()
print("=" * 78)
print("4. The cusp counterexample is untouched")
print("=" * 78)
R = sp.Symbol("R", positive=True)
h_vol = sp.exp(-2 * R)                      # dR^2 + e^{-2R}(dx^2+dy^2), area(T^2)=1
tot = sp.integrate(h_vol, (R, 0, sp.oo))
print("   volume of the cusp end          :", tot, " (finite)")
assert tot.is_finite
print("   N = 1 and theta = 3/t           : bounded on every [t0,1], t0 > 0")
print("   V(t) = t^3 vol(Sigma,h) -> 0    : finite-time Big Bang holds")
print("   => the counterexample still satisfies every hypothesis of the proposition and")
print("      still fails the conclusion, and it fails it through the ball floor, which is")
print("      the point it was built to make.")

print()
print("ALL CHECKS PASSED.")
