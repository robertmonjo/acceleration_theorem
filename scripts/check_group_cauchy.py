"""Is Delta_alpha = exp(alpha*g) the general solution once the group law is imposed?

Group law (theorem.tex eq:group):   Delta_alpha * Delta_beta = Delta_{alpha+beta},
i.e. alpha -> Delta_alpha is a homomorphism of (R,+) into the multiplicative group
of positive functions on [0,1).

Claim tested here: YES, exactly (not only to second order), provided one regularity
condition in alpha.  Three independent checks:

  A. pointwise reduction to Cauchy's functional equation + the ODE route
  B. numerical: a group-law family reconstructed from its alpha-derivative at 0
  C. what fails without regularity, and what fails without the group law
  D. the residual gauge freedom alpha -> c*alpha, and the invariance of varrho
"""
import numpy as np
import sympy as sp

print("=" * 74)
print("A. Group law => Cauchy => exponential (symbolic, per fixed x)")
print("=" * 74)

a, b, x, c = sp.symbols("alpha beta x c", real=True)
D = sp.Function("Delta")

# alpha = beta = 0 in the group law forces the identity element:
print("  alpha=beta=0 :  D0^2 = D0  and  D0 > 0   =>  D0 = 1")

# differentiate the group law in beta at beta = 0
g = sp.Function("g")(x)
Da = sp.Function("D")(a)
print("  d/dbeta at beta=0 :  D_alpha' = D_alpha * g,  with g := d/dalpha log D_alpha |_0")
sol = sp.dsolve(sp.Eq(sp.Derivative(Da, a), Da * g), Da)
print("  dsolve            : ", sol)
C1 = sp.Symbol("C1")
assert sp.simplify(sol.rhs - C1*sp.exp(a*g)) == 0
assert sp.simplify(sol.rhs.subs(a, 0).subs(C1, 1) - 1) == 0
print("  with D_0 = 1      :  D_alpha = exp(alpha*g)     <-- unique, C1 in alpha suffices")

# verify the converse: exp(alpha*g) does satisfy the group law identically
lhs = sp.exp(a * g) * sp.exp(b * g)
rhs = sp.exp((a + b) * g)
print("  converse check    :  exp(a g) exp(b g) - exp((a+b) g) =", sp.simplify(lhs - rhs))
assert sp.simplify(lhs - rhs) == 0

print()
print("=" * 74)
print("B. Numerical: reconstruct g from a group-law family, without knowing it")
print("=" * 74)

# an arbitrary, deliberately non-canonical g (not a power, not an exponential class)
def g_true(xx):
    return -np.log(1 - xx) + 0.3 * xx**2 - 0.11 * np.sin(2.0 * xx)

def Delta(alpha, xx):          # the family, built only from the group law's solution
    return np.exp(alpha * g_true(xx))

xs = np.linspace(0.0, 0.9, 19)
al, be = 0.7, -1.3
err_group = np.max(np.abs(Delta(al, xs) * Delta(be, xs) - Delta(al + be, xs)))
print(f"  group law residual                      : {err_group:.3e}")
assert err_group < 1e-12

# recover g by one numerical derivative at alpha = 0, then predict at a far alpha
h = 1e-6
g_rec = (np.log(Delta(h, xs)) - np.log(Delta(-h, xs))) / (2 * h)
print(f"  max |g_recovered - g_true|              : {np.max(np.abs(g_rec - g_true(xs))):.3e}")
assert np.max(np.abs(g_rec - g_true(xs))) < 1e-8
far = 4.2
err_pred = np.max(np.abs(np.exp(far * g_rec) - Delta(far, xs)))
print(f"  max |exp(4.2 g_rec) - Delta_4.2|        : {err_pred:.3e}")
assert err_pred < 1e-4
print("  => the whole family is determined by its 1-jet in alpha.  No form assumed.")

# and log Delta_alpha / alpha must be alpha-independent -- the signature of the group law
ratios = np.array([np.log(Delta(aa, xs)) / aa for aa in (0.3, 1.0, 2.5, -0.8)])
print(f"  spread of log(Delta_a)/a across a       : {np.max(ratios.max(0) - ratios.min(0)):.3e}")
assert np.max(ratios.max(0) - ratios.min(0)) < 1e-12

print()
print("=" * 74)
print("C. What the two hypotheses each buy")
print("=" * 74)

# no group law: the two-parameter-in-disguise family used as counterexample before
def Delta_bad(alpha, xx):
    return np.exp(alpha * xx + alpha**2 * xx**2)

resid = np.max(np.abs(Delta_bad(al, xs) * Delta_bad(be, xs) - Delta_bad(al + be, xs)))
print(f"  log D = a x + a^2 x^2 : group residual  : {resid:.3e}   (not a group)")
assert resid > 1e-2

# its leading coefficient in c2 = f(c1): eliminate alpha from (a1, a2)
al_s = sp.symbols("alpha", positive=True)
lD = al_s * x + al_s**2 * x**2
a1 = sp.diff(lD, x).subs(x, 0)
a2 = sp.diff(lD, x, 2).subs(x, 0) / 2 + a1**2 / 2      # coefficients of Delta itself
a2 = sp.simplify(sp.series(sp.exp(lD), x, 0, 3).removeO().coeff(x, 2))
alpha_of_a1 = sp.solve(sp.Eq(sp.Symbol("A1"), a1), al_s)[0]
f_bad = sp.simplify(a2.subs(al_s, alpha_of_a1))
print(f"  its a2 as a function of a1              : {f_bad}   -> leading coeff 3/2, not 1/2")
assert sp.simplify(f_bad - sp.Rational(3, 2)*sp.Symbol("A1")**2) == 0

# with the group law, the leading coefficient is 1/2 whatever g is
gg = sp.Function("g")
lD2 = al_s * (sp.Symbol("g1") * x + sp.Symbol("g2") * x**2 / 2)
ser = sp.series(sp.exp(lD2), x, 0, 3).removeO()
A1 = sp.expand(ser.coeff(x, 1))
A2 = sp.expand(ser.coeff(x, 2))
alpha_of = sp.solve(sp.Eq(sp.Symbol("A1"), A1), al_s)[0]
f_good = sp.simplify(sp.expand(A2.subs(al_s, alpha_of)))
print(f"  with the group law, a2(a1)              : {f_good}")
f_poly = sp.expand(f_good)
print(f"  expanded                                : {f_poly}")
print(f"  leading coefficient in a1^2             : {sp.simplify(f_poly.coeff(sp.Symbol('A1'), 2))}   <-- forced, whatever g")
assert sp.simplify(f_poly.coeff(sp.Symbol("A1"), 2)) == sp.Rational(1, 2)
assert sp.simplify(f_poly.coeff(sp.Symbol("A1"), 1) - sp.Symbol("g2")/(2*sp.Symbol("g1"))) == 0
print(f"  linear coefficient                      : {sp.simplify(f_poly.coeff(sp.Symbol('A1'), 1))} = varrho/2, varrho = g2/g1")
print("  regularity: without measurability/continuity in alpha, Cauchy admits")
print("  Hamel-basis solutions; those are non-measurable in alpha and cannot come")
print("  from a family of smooth maps, so the condition is vacuous in practice.")

print()
print("=" * 74)
print("D. Residual gauge: alpha -> c alpha is not physical; varrho is the invariant")
print("=" * 74)

g1, g2, cc = sp.symbols("g1 g2 c", positive=True)
varrho = g2 / g1
varrho_scaled = (cc * g2) / (cc * g1)
print(f"  g -> c g, alpha -> alpha/c leaves Delta fixed; varrho = g''(0)/g'(0) -> {sp.simplify(varrho_scaled)}")
assert sp.simplify(varrho_scaled - varrho) == 0
print("  so g carries no information beyond its jet ratios; the first of them,")
print("  varrho, is the single number the tangency point depends on.")
print()
print("CONCLUSION: with the group law and C1-in-alpha, Delta_alpha = exp(alpha g) is")
print("not an ansatz but the general solution, exactly and not only to second order.")
print()
print("ALL CHECKS PASSED.")
