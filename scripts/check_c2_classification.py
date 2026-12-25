"""Which functions of the chain are C^2 and which are not, and why.

The point to make precise: nothing in the construction is pathological in its own variable.  Every
function is smooth where it is naturally defined.  What decides C^2 is how a function of the radius
composes with r = |x| in the observer's three-space:

    a smooth EVEN function of r is a smooth function of x, because it is a function of r^2 = |x|^2;
    a nonzero first derivative at r = 0 produces a term in |x|, which is C^0 and not C^1;
    that term times x gives |x|x, which is C^1 and not C^2.

So the test for each object is only: is its first derivative at the observer zero?
"""
import sympy as sp

r, gam, nu, k, t, t0, s_, zeta, x = sp.symbols("r gamma nu k t t_0 s zeta x", positive=True)

print("=" * 92)
print("g00. the criterion")
print("=" * 92)
f = sp.Function("f")
print("  f(|x|)      is C^1 at 0  <=>  f'(0) = 0")
print("  f(|x|) x    is C^2 at 0  <=>  f'(0) = 0")
print("  and for a rotationally symmetric smooth function, even in r IS regular in x,")
print("  since an even smooth f(r) is a smooth function of r^2 = |x|^2.")
# one-dimensional section of Phi(x) = h(|x|) x with h(r) = 1 + c r: the one-sided second
# derivatives at 0 are +2c and -2c, so Phi is C^2 at 0 exactly when c = 0
cc, xx = sp.symbols("c xx", real=True)
right = sp.diff(xx*(1 + cc*xx), xx, 2).subs(xx, 0)       # x > 0, |x| = x
left = sp.diff(xx*(1 - cc*xx), xx, 2).subs(xx, 0)        # x < 0, |x| = -x
first_r = sp.diff(xx*(1 + cc*xx), xx).subs(xx, 0)
first_l = sp.diff(xx*(1 - cc*xx), xx).subs(xx, 0)
assert first_r == first_l == 1                           # C^1 for every c
assert sp.simplify(right - left - 4*cc) == 0             # jump 4c in the second derivative
assert sp.solve(sp.Eq(right, left), cc) == [0]           # C^2  <=>  c = 0

print()
print("=" * 92)
print("B. each object, and its first derivative at the observer")
print("=" * 92)

rows = []

# --- metric functions, in r'
b = sp.sqrt(1 - k*r**2)
g00 = 1 + 2*(b - 1)/k
for nm, e in [("b(r') = sqrt(1-k r'^2)", b), ("g00(r') = 1 + 2(b-1)/k", g00)]:
    d1 = sp.simplify(sp.diff(e, r).subs(r, 0))
    assert d1 == 0
    assert sp.simplify(e.subs(r, -r) - e) == 0             # even in r'
    rows.append((nm, "r'", str(d1), "even in r'", "C-infinity in x"))

# --- projection factor at fixed t: perspective
lam = (1 + zeta)/((t/t0)*sp.cos(gam) + zeta)
d1 = sp.simplify(sp.diff(lam, gam).subs(gam, 0))
assert d1 == 0 and sp.simplify(lam.subs(gam, -gam) - lam) == 0
rows.append(("Lambda(t,gamma') at fixed t", "gamma'", str(d1), "even in gamma'", "C-infinity in x"))

# --- the past light cone
rp = nu*sp.sin(gam)
T = sp.series(1 - rp + rp**2, gam, 0, 4).removeO()
d1 = sp.simplify(sp.diff(T*t0, gam).subs(gam, 0))
assert sp.simplify(d1 + nu*t0) == 0                        # t'(0) = -nu t_0 != 0
rows.append(("t(gamma') on the past cone", "gamma'", str(d1), "ODD at the observer", "C^0, NOT C^1"))

# --- the distortion along the cone
D = sp.series((lam.subs(t, t0*T))**s_, gam, 0, 3).removeO()
d1 = sp.simplify(D.coeff(gam, 1))
assert sp.simplify(d1 - nu*s_/(1 + zeta)) == 0             # nonzero first coefficient
rows.append(("Delta = Lambda(t(gamma'),gamma')^s", "gamma'", str(d1), "inherits the vertex", "C^0, NOT C^1"))

# --- the envelope
W = x + sp.Symbol("w_3")*x**3
assert sp.expand(W.subs(x, -x) + W) == 0                   # odd: no quadratic term
rows.append(("W(xi) = xi + w_3 xi^3", "xi", "1", "odd through order 3", "no parity effect"))

# --- the radial profile and the map
c1, c2 = sp.symbols("c_1 c_2", real=True)
p = r + c1*r**2 + c2*r**3
h = sp.simplify(p/r)
d1 = sp.simplify(sp.diff(h, r).subs(r, 0))
assert sp.simplify(d1 - c1) == 0                           # h'(0) = c_1
rows.append(("p(u) = u + c_1u^2 + c_2u^3", "u", "1", "analytic on u >= 0", "not a map of x"))
rows.append(("h(r) = p(r)/r", "r", str(d1), "analytic in r", "not a map of x"))
rows.append(("Phi(x) = h(|x|) x", "x", str(d1) + " (= c_1)", "carries c_1 |x| x", "C^1, NOT C^2 if c_1 != 0"))

print(f"  {'object':<36}{'variable':>10}{'d/dvar at 0':>22}{'parity':>22}{'as a map of x':>26}")
for nm, v, d, par, cl in rows:
    print(f"  {nm:<36}{v:>10}{d:>22}{par:>22}{cl:>26}")

print()
print("=" * 92)
print("C. reading")
print("=" * 92)
print("  Everything is smooth in its own variable.  p is analytic; h is analytic; Lambda is")
print("  analytic and even; the metric functions are analytic and even.  The single object with a")
print("  nonzero first derivative at the observer is the LIGHT CONE, t'(0) = -nu t_0, and that is")
print("  a vertex, not a pathology: lookback time has a cone point at the observer in any")
print("  spacetime.  Delta inherits it, and Phi = h(|x|)x turns it into the term c_1 |x| x, which")
print("  is C^1 and not C^2.")
print()
print("  The metric has no such vertex, which is the same statement as q_base = 0: the apparent")
print("  acceleration cannot come from the metric.  And the envelope is odd through third order,")
print("  so it never touches c_1: it can only move c_2.")
print()
print("ALL CHECKS PASSED.")
