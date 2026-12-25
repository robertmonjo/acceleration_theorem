# -*- coding: utf-8 -*-
"""The conformal chart of a slice of constant curvature, for either sign, and what it costs.

A slice of constant curvature `K` is written `dr^2 + S_K(r)^2 dOmega^2` with the sine function
of the space form,

    S_K(r) = sin(sqrt K r)/sqrt K   (K>0),     r   (K=0),     sinh(sqrt|K| r)/sqrt|K|   (K<0),

all three being the solution of `S'' = -K S`, `S(0)=0`, `S'(0)=1`.

Part A integrates the conformality condition `rho'(r) = rho(r)/S_K(r)` for each sign. The
solutions are `tan`, the identity and `tanh`, and under the single normalisation `rho'(0)=1` they
are one analytic family: `rho(r) = (2/sqrt K) tan(sqrt K r/2)`, continued to `K<0` as `tanh`.

Part B reads the jet. In every case

    rho(r) = r + (K/12) r^3 + O(r^5) ,

so the conformal chart has no quadratic term and its cubic coefficient **carries the sign of the
curvature**. Hence `rho(r)>r` for `K>0`, `rho(r)=r` for `K=0` and `rho(r)<r` for `K<0`: once the
chart is fixed by conformality, expansion is not an assumption but a consequence of the sign of
`K`. That is the statement positive curvature does support; what it does not support is a claim
about an arbitrary chart, since the orthographic and equal-area maps of the same positively
curved slice contract (`check_curvature_does_not_fix_growth.py`).

Part C applies it to the slices of the cone, which are three-spheres of radius `nu t`, hence of
curvature `K = 1/(nu t)^2 > 0` at every time. The conformal chart of such a slice therefore
expands, and the growth required of a projection factor holds on the slice with no further
hypothesis. The quadratic coefficient `c_1` stays zero there, so the inferred deceleration still
comes from sampling along the cone and not from the curvature.
"""
import sympy as sp

r, K = sp.symbols("r K", real=True)
Kp = sp.Symbol("K", positive=True)

print("=" * 78)
print("A. Conformality for each sign of the curvature")
print("=" * 78)
print("   slice  dr^2 + S_K(r)^2 dOmega^2,   S'' = -K S,  S(0)=0, S'(0)=1")
print("   conformal radial chart:  rho'(r) = rho(r)/S_K(r)")
print()

CASES = [
    ("K > 0", sp.sin(sp.sqrt(Kp) * r) / sp.sqrt(Kp),
     2 / sp.sqrt(Kp) * sp.tan(sp.sqrt(Kp) * r / 2), "tan"),
    ("K = 0", r, r, "identity"),
    ("K < 0", sp.sinh(sp.sqrt(Kp) * r) / sp.sqrt(Kp),
     2 / sp.sqrt(Kp) * sp.tanh(sp.sqrt(Kp) * r / 2), "tanh"),
]

for name, S, rho, word in CASES:
    # S solves the Jacobi equation with the right sign
    sign = 1 if ">" in name else (-1 if "<" in name else 0)
    jac = sp.simplify(sp.diff(S, r, 2) + sign * Kp * S)
    assert jac == 0, (name, jac)
    # rho solves the conformality equation
    resid = sp.simplify(sp.diff(rho, r) - rho / S)
    assert resid == 0, (name, resid)
    slope = sp.limit(sp.diff(rho, r), r, 0)
    assert sp.simplify(slope - 1) == 0, (name, slope)
    print("   %-7s S = %-28s rho = %-34s (%s), rho'(0) = 1"
          % (name, S, rho, word))

print()
print("   each is the unique solution: the equation is separable, d rho/rho = dr/S_K(r),")
print("   so the chart is determined up to the constant that rho'(0)=1 fixes.")

print()
print("=" * 78)
print("B. One jet covers the three cases, and it carries the sign of K")
print("=" * 78)

# signed K: the K>0 branch continued analytically
rho_signed = 2 / sp.sqrt(K) * sp.tan(sp.sqrt(K) * r / 2)
ser = sp.series(rho_signed, r, 0, 6).removeO()
ser = sp.simplify(sp.expand(ser))
print("   rho(r) = (2/sqrt K) tan(sqrt K r / 2)  =  %s" % ser)
c2 = sp.simplify(ser.coeff(r, 3))
c1 = sp.simplify(ser.coeff(r, 2))
print()
print("   quadratic coefficient: %s" % c1)
print("   cubic coefficient:     %s" % c2)
assert c1 == 0
assert sp.simplify(c2 - K / 12) == 0

# the three signs, read off the same formula and checked against the closed forms
print()
print("   %-8s %-18s %s" % ("case", "cubic coefficient", "rho(r) against r"))
print("   " + "-" * 56)
for name, S, rho, word in CASES:
    sign = 1 if ">" in name else (-1 if "<" in name else 0)
    jet = sp.simplify(sp.series(rho, r, 0, 4).removeO().coeff(r, 3))
    expected = sp.simplify(sp.Rational(1, 12) * sign * Kp)
    assert sp.simplify(jet - expected) == 0, (name, jet, expected)
    rel = {1: "rho(r) > r  expands", 0: "rho(r) = r  identity",
           -1: "rho(r) < r  contracts"}[sign]
    print("   %-8s %-18s %s" % (name, jet, rel))

# and a numerical guard, away from the origin, not only in the jet
print()
print("   numerical check away from the origin (K = +1 and K = -1, unit curvature):")
for name, rho, sign in [("tan ", 2 * sp.tan(r / 2), 1),
                        ("tanh", 2 * sp.tanh(r / 2), -1)]:
    for rv in [0.2, 0.7, 1.4, 2.0]:
        val = float(rho.subs(r, rv))
        assert (val > rv) if sign > 0 else (val < rv), (name, rv, val)
    print("      %s  rho(r) %s r at r = 0.2, 0.7, 1.4, 2.0"
          % (name, ">" if sign > 0 else "<"))

print()
print("=" * 78)
print("C. The slices of the cone, where K > 0 at every time")
print("=" * 78)

nu, t = sp.symbols("nu t", positive=True)
Kslice = 1 / (nu * t) ** 2
print("   a slice is a three-sphere of radius nu t, so K = %s > 0 for every t" % Kslice)
c2_slice = sp.simplify(Kslice / 12)
print("   conformal chart of that slice:  cubic coefficient K/12 = %s > 0" % c2_slice)
print()
print("   so rho(r) > r at every positive r: the conformal chart of a slice of the cone")
print("   expands, and the growth required of a projection factor needs no extra")
print("   hypothesis on the slice.")
print()
print("   what it does NOT give: the quadratic coefficient is zero in the conformal")
print("   chart, for every K, so q_app = -2c_1 is untouched by this and still comes")
print("   from sampling along the past light cone.")

print()
print("-" * 78)
print("B2. the distortion ratio rho(r)/r, which is what the definition needs")
print("-" * 78)

x = sp.Symbol("x", positive=True)
for name, ratio, sign in [("K > 0,  tan(x)/x ", sp.tan(x) / x, 1),
                          ("K < 0,  tanh(x)/x", sp.tanh(x) / x, -1)]:
    lim0 = sp.limit(ratio, x, 0)
    assert sp.simplify(lim0 - 1) == 0, name
    der = sp.simplify(sp.diff(ratio, x))
    vals = [float(der.subs(x, xv)) for xv in [0.1, 0.4, 0.9, 1.3]]
    rats = [float(ratio.subs(x, xv)) for xv in [0.1, 0.4, 0.9, 1.3]]
    if sign > 0:
        assert all(v > 0 for v in vals), (name, vals)
        assert all(rv > 1 for rv in rats), (name, rats)
        word = "strictly increasing, and > 1"
    else:
        assert all(v < 0 for v in vals), (name, vals)
        assert all(rv < 1 for rv in rats), (name, rats)
        word = "strictly decreasing, and < 1"
    print("   %s   ratio -> 1 at the observer, %s" % (name, word))

print()
print("   that ratio is the projection factor of the conformal chart, written in the")
print("   slice's own geodesic distance and free of any convention for the image plane.")
print("   Positive curvature therefore gives the growth the definition requires, and")
print("   negative curvature reverses it. This is the half of the intuition that holds.")

print()
print("=" * 78)
print("D. The exponent distorts the far field and cannot touch the quadratic term")
print("=" * 78)

g, al, a2, a4 = sp.symbols("gamma alpha a_2 a_4", positive=True)

print("   the generalisation of the chart is u = gamma Delta(gamma)^alpha, and alpha does")
print("   change the distant distances. What it cannot change is the parity.")
print()

# a general even, positive, normalised factor
Dgen = 1 + a2 * g ** 2 + a4 * g ** 4
assert sp.simplify(Dgen.subs(g, -g) - Dgen) == 0
print("   take any even factor Delta = 1 + a_2 gamma^2 + a_4 gamma^4 + ... , Delta(0)=1")

u = g * Dgen ** al
ser = sp.series(u, g, 0, 5).removeO().expand()
q = sp.simplify(ser.coeff(g, 2))
c = sp.simplify(ser.coeff(g, 3))
print("   u = gamma Delta^alpha   ->   quadratic coefficient %s" % q)
print("                                cubic coefficient     %s" % c)
assert q == 0
assert sp.simplify(c - al * a2) == 0

print()
print("   the quadratic coefficient vanishes for EVERY alpha > 0, because a power of an")
print("   even positive function is even and gamma times an even function is odd. The")
print("   cubic one is alpha a_2: the exponent rescales the far field, nothing more.")

# the two even factors in play: the conformal chart and the perspective factor
K = sp.Symbol("K", positive=True)
conf = sp.tan(sp.sqrt(K) * g / 2) / (sp.sqrt(K) * g / 2)
zeta = sp.Symbol("zeta", positive=True)
persp = (1 + zeta) / (sp.cos(g) + zeta)
for name, D in [("conformal chart, Delta = rho/gamma", conf),
                ("perspective factor on the slice", persp)]:
    assert sp.simplify(sp.series(D.subs(g, -g) - D, g, 0, 6).removeO()) == 0, name
    for alv in [sp.Rational(1, 2), 1, 2, sp.Rational(7, 3)]:
        cc = sp.simplify(sp.series(g * D ** alv, g, 0, 3).removeO().coeff(g, 2))
        assert cc == 0, (name, alv, cc)
    print("   %-36s even; c_1 = 0 for alpha = 1/2, 1, 2, 7/3" % name)

print()
print("   so a generalised conformality cannot be what fixes the sign: it distorts the")
print("   far field through alpha and leaves the quadratic coefficient at zero. On the")
print("   slice c_1 = 0 whatever alpha is, and only the time term of the total")
print("   derivative along the cone makes it non-zero.")

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   Fix the chart by conformality and the intuition becomes a theorem: the cubic")
print("   coefficient of the conformal chart is K/12, so the chart expands exactly when")
print("   the curvature is positive, is the identity when the slice is flat, and")
print("   contracts when the curvature is negative. The slices of the cone have K > 0,")
print("   so expansion there is derived. The sign of the inferred deceleration is a")
print("   separate matter and belongs to the light cone.")
print()
print("ALL CHECKS PASSED.")
