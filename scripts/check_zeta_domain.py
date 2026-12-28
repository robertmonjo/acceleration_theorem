"""The admissible domain of the perspective pole, and why zeta > -1 needs no assuming.

The pole sits on the axis through the observer at y^4 = -zeta nu t_o, and the slice at the observer's
present is the sphere |y| = nu t_o, whose points have y^4 in [-nu t_o, +nu t_o].  Requiring the pole
to be a point of the axis segment that the slice spans therefore bounds zeta on both sides at once:
y^4 <= +1 gives zeta >= -1 and y^4 >= -1 gives zeta <= 1, in units of nu t_o.  Removing the
degenerate endpoint leaves zeta in (-1, 1], so the condition zeta > -1 is not a hypothesis of the
theorem but a consequence of where a pole can be.  The upper end bounds the jet coefficient from
below.  Notation of this script: s is the exponent alpha of eq:idfactor.
"""
import sympy as sp

zeta, s, t, to, nu, gam, k = sp.symbols("zeta s t t_o nu gamma k", real=True)

print("=" * 88)
print("A. the pole is confined by the extent of the slice")
print("=" * 88)
y_pole = -zeta                                            # in units of nu t_o
print(f"  slice:  y^4/nu t_o in [-1, +1]      pole:  y^4/nu t_o = {y_pole}")
lo = sp.solve(sp.Le(y_pole, 1), zeta)                     # pole not above the image plane
hi = sp.solve(sp.Ge(y_pole, -1), zeta)                    # pole not beyond the antipode
print(f"  y^4 <= +1  (not above the observer's plane)  =>  {lo}")
print(f"  y^4 >= -1  (not beyond the antipode)         =>  {hi}")
assert lo.canonical == sp.Ge(zeta, -1).canonical, lo
assert hi.canonical == sp.Le(zeta, 1).canonical, hi
print("  together:  zeta in [-1, 1];  and zeta = -1 puts the pole on the image plane itself,")
print("  where the map degenerates, so the admissible domain is  zeta in (-1, 1].")

print()
print("=" * 88)
print("B. the sign of c_1 is then automatic, and bounded away from zero")
print("=" * 88)
Lam = (1 + zeta)/((t/to)*sp.cos(gam) + zeta)
assert sp.simplify(Lam.subs({t: to, gam: 0})) == 1, "Lambda is not normalised at the observer"
dLam = sp.diff(Lam, t).subs({t: to, gam: 0})
c1 = sp.simplify(sp.sqrt(k)*s*(-to/sp.sqrt(k))*dLam)      # t'(0) = -nu t_o and nu = k^{-1/2}
print(f"  c_1 = {sp.simplify(c1)}      (no k)")
assert sp.simplify(c1 - s/(1 + zeta)) == 0
print("  on zeta in (-1, 1] the denominator 1 + zeta runs over (0, 2], hence")
print("      c_1 = s/(1+zeta) >= s/2 > 0 ,")
print("  with equality exactly at the stereographic pole zeta = 1.")
for zv in [1, sp.Rational(1, 2), 0, sp.Rational(-1, 2), sp.Rational(-9, 10)]:
    assert sp.Rational(1, 1)/(1 + zv) >= sp.Rational(1, 2)
assert sp.Rational(1, 1)/(1 + 1) == sp.Rational(1, 2)

print()
print("=" * 88)
print("C. the admissible poles")
print("=" * 88)
print(f"  {'zeta':>7} | {'pole y^4':>9} | {'what it is':<30} | {'c_1 (s=1)':>10} | {'q_app':>10}")
for zv, what in [(1, "antipode: stereographic"), (sp.Rational(1, 2), "between centre and antipode"),
                 (0, "centre of the slice"), (sp.Rational(-1, 2), "halfway to the observer"),
                 (sp.Rational(-9, 10), "close to the observer's plane")]:
    cv = sp.Rational(1, 1)/(1 + zv)
    print(f"  {float(zv):>7.2f} | {float(-zv):>9.2f} | {what:<30} | {float(cv):>10.6f} | "
          f"{float(-2*cv):>10.6f}")
print()
print("  The stereographic pole gives the least apparent acceleration of the admissible range;")
print("  every other pole gives more.  Apparent deceleration would need zeta < -1, that is a pole")
print("  outside the slice on the far side of the observer's own plane, which projects nothing")
print("  that the observer sees.")
