"""The cone from the clock, in a form that also covers the null case.

The idea is not to postulate temporal homogeneity, but to IMPOSE that the proper time of
the comoving observer be the cosmic time of the ambient, and let constancy follow.

The difficulty is that at `k=1` the comoving line is NULL and has no proper time. It does
have an AFFINE PARAMETER. So the correct statement is:

    Definition. g00 comoving observer is a line: the curve traced in the ambient by a point
    of fixed comoving position.

    H2. Ambient time `t` is an affine parameter of the comoving observers.

  - timelike case: an affine parameter IS proper time up to units and origin,
    `tau = beta_o t + tau_0`.
  - null case (k=1): there is no proper time, but the affine parameter exists all the same
    and the statement does not change. No division, no undefined ratio.

g00 note on the statement. "The lines are not accelerated" must NOT go inside the hypothesis:
that is exactly what one wants to read off it. The two statements are EQUIVALENT, so the
choice is which one is primitive. The primitive is the clock, because that is what the
observer has; zero acceleration is its geometric content, not a separate ingredient.

Run:  python check_affine_clock.py
"""

import sympy as sp

t = sp.Symbol("t", positive=True)
nu = sp.Symbol("nu", positive=True)
alpha, L = sp.symbols("alpha L", nonzero=True)
R = sp.Function("R")

print(__doc__)
print("=" * 78)

# ---------------------------------------------------------------- 1
print("\n1. H2 as an equation, and what comes out of it")
print("   comoving observer = the line  X(t) = (t, R(t) n_0),  n_0 a fixed unit vector")
print("   `t` is an affine parameter of X  <=>  the tangent is parallel transported")
print("                                    <=>  X''(t) = 0   (flat ambient)")
print("   X''(t) = (0, R''(t))   =>   H2  <=>  R'' = 0")
print("   By isotropy it is enough to require it of ONE line: O(4) makes them equivalent.")

sol = sp.dsolve(sp.Eq(sp.diff(R(t), t, 2), 0), R(t))
print(f"   R'' = 0  =>  {sol}")
print("   origin at finite time  =>  C1 = 0  =>  R = nu t   ==>  THE CONE")
assert sp.diff(nu * t, t, 2) == 0

# the norm comes out as a COROLLARY, not as an axiom
norm = sp.simplify(1 - sp.diff(nu * t, t) ** 2)
print(f"\n   and then eta(V,V) = 1 - R'^2 = {norm}: constant as a CONSEQUENCE.")
print("   'no privileged epoch' stops being a hypothesis and becomes a corollary.")

# ---------------------------------------------------------------- 2
print("\n" + "=" * 78)
print("\n2. The hypothesis has teeth: the ambient acceleration of the rejected profiles")
print("   R'' is EXACTLY the ambient 4-acceleration of the comoving matter.\n")
profiles = [
    ("cone               R = nu t", nu * t),
    ("level alpha != 0   R = sqrt(nu^2 t^2 - alpha)", sp.sqrt(nu**2 * t**2 - alpha)),
    ("closed LCDM        R = t^(2/3)", t ** sp.Rational(2, 3)),
    ("external scale L   R = t + t^2/L", t + t**2 / L),
]
print(f"   {'profile':46s} {'R'' (ambient acceleration)'}")
print("   " + "-" * 72)
for name, Rf in profiles:
    acc = sp.simplify(sp.diff(Rf, t, 2))
    print(f"   {name:46s} {acc}")

acc_q = sp.simplify(sp.diff(sp.sqrt(nu**2 * t**2 - alpha), t, 2))
acc_q = sp.simplify(acc_q.rewrite(sp.Pow))
print(f"\n   For the quadric levels:  R'' = {sp.simplify(acc_q)}")
print("   that is  R'' = -alpha nu^2 / R^3 :  ZERO if and only if alpha = 0.")
print("   => `alpha` is NOT a shape parameter without meaning: it is the EXTERNAL FORCE")
print("      on the comoving matter. The hypothesis says 'there is no external force',")
print("      and alpha = 0 follows without comparing cases or invoking naturalness.")
chk = sp.simplify(acc_q + alpha * nu**2 / (nu**2 * t**2 - alpha) ** sp.Rational(3, 2))
assert chk == 0, chk
assert sp.simplify(acc_q.subs(alpha, 0)) == 0

# ---------------------------------------------------------------- 3
print("\n" + "=" * 78)
print("\n3. The null case: why the affine statement does not degenerate")
k = sp.Symbol("k", positive=True)
nu_of_k = 1 / sp.sqrt(k)
for kv in [1, sp.Rational(3, 2), 2]:
    nv = nu_of_k.subs(k, kv)
    n2 = sp.simplify(1 - nv**2)
    char = "NULL" if n2 == 0 else "timelike"
    tau = "does not exist" if n2 == 0 else f"tau = {sp.sqrt(n2)} t + tau_0"
    print(f"   k = {str(kv):5s}  eta(V,V) = {n2}   line {char:9s}  proper time: {tau}")
print("\n   the straight line X(t) = (t, nu t n_0) is an ambient geodesic for EVERY nu, nu=1 included.")
print("   The affine parameter always exists; proper time only if the line is timelike.")
print("   So H2 is non-degenerate over the whole domain, and at k=1 it says what it must:")
print("   the comoving lines are NULL GENERATORS of the light cone of the origin.")

# ---------------------------------------------------------------- 4
print("\n" + "=" * 78)
print("\n4. And the physical clock: where the affine statement is exact")
r = sp.Symbol("r", nonnegative=True)
b = sp.sqrt(1 - k * r**2)
g00 = 2 * (b - 1) / k + 1
print(f"   reconstruction:  g_00 = g00 = {g00}")
print(f"   g00(r=0) = {sp.simplify(g00.subs(r, 0))}  exactly, for every k")
assert sp.simplify(g00.subs(r, 0)) == 1
print("   => the PHYSICAL proper time of the comoving observer is  d tau_obs = dt,")
print("      with factor 1: not a free factor, and valid at k = 1 too.")
print("\n   So the clock is stated twice and both statements are true:")
print("     - in the ambient:       `t` is the affine parameter of the comoving geodesic  (HYPOTHESIS)")
print("     - in the reconstruction: `t` is the proper time of the observer               (THEOREM)")
print("   They do not conflict because g is not isometric to h (Thm. noniso): proper time")
print("   in h is beta_o t and in g it is t. The physical one is that of g.")

print("\n" + "=" * 78)
print("""
THE RESULTING CHAIN

  1. closedness + isotropy           ->  |y| = R(t), R arbitrary
  2. H2: comoving lines inertial in the ambient, `t` an affine parameter
                                     ->  R'' = 0  ->  R = nu t  ->  THE CONE
       corollaries: a quadric a posteriori; eta(V,V) constant; homothety L_{t d_t} g = 2g
  3. non-isometric reconstruction    ->  g_00(t,0) = 1  ->  d tau_obs = dt
  4. ADM (CQG2020)                   ->  k = 1  ->  the comoving congruence is NULL,
                                          and the cone is the light cone of the origin

  No naturalness, no quadric class, no undefined ratio. And `alpha` has a physical reading:
  it is the ambient acceleration of the comoving matter, and H2 says there is none.
""")
print("ALL ASSERTS PASSED")
