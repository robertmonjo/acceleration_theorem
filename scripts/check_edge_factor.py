"""Edge factors: Delta independent of tau with 1/Delta a polynomial vanishing only at the edge gamma_k.

A. 1/Delta = gamma_k^(-n) (gamma_k - gamma')^n, so Delta = (1 - gamma'/gamma_k)^(-n) and Delta^alpha depends
   on n alpha alone.
B. c_1 = sqrt(k) n alpha/gamma_k > 0 from the quadratic coefficient of the identification in d, gamma' = sqrt(k) d,
   for any envelope without a quadratic term.
C. the cumulants of log Delta^alpha in gamma_hat = gamma'/gamma_k are L_1 = n alpha, L_2 = n alpha/2, so varrho = 1.
D. a pole behind the observer, (1 - gamma'/gamma_0)^(-1) with gamma_0 < 0, is finite and positive on the chart but
   gives c_1 < 0.
"""
import sympy as sp

g, gk, al, k, d, w3, gh = sp.symbols("gamma gamma_k alpha k d w_3 gammahat", positive=True)
n = sp.Symbol("n", positive=True, integer=True)

Delta = (1 - g/gk)**(-n)
assert sp.simplify(Delta.subs(g, 0) - 1) == 0
assert sp.simplify(1/Delta - gk**(-n)*(gk - g)**n) == 0
for vals in ({g: 0.3, gk: 1.047, n: 1, al: 0.28}, {g: 0.9, gk: 1.047, n: 3, al: 0.5}):   # on the chart
    assert abs(float((Delta**al).subs(vals)) - float(((1 - g/gk)**(-n*al)).subs(vals))) < 1e-12
print("A. Delta = (1 - gamma'/gamma_k)^(-n), Delta^alpha = (1 - gamma'/gamma_k)^(-n alpha)")

u = g*sp.exp(-n*al*sp.log(1 - g/gk))
F = u + w3*u**3
ident = sp.series(F.subs(g, sp.sqrt(k)*d)/sp.sqrt(k), d, 0, 3).removeO()
c1 = sp.simplify(sp.expand(ident).coeff(d, 2))
assert sp.simplify(c1 - sp.sqrt(k)*n*al/gk) == 0
print("B. c_1 =", c1)

logD = sp.expand(sp.series(-n*al*sp.log(1 - gh), gh, 0, 3).removeO())
L1, L2 = logD.coeff(gh, 1), logD.coeff(gh, 2)
assert sp.simplify(L1 - n*al) == 0 and sp.simplify(L2 - n*al/2) == 0 and sp.simplify(2*L2/L1 - 1) == 0
print("C. L_1 = n alpha, L_2 = n alpha/2, varrho = 1")

g0 = sp.Symbol("gamma_0", negative=True)
ub = g*(1 - g/g0)**(-al)
c1b = sp.simplify(sp.expand(sp.series(ub.subs(g, sp.sqrt(k)*d)/sp.sqrt(k), d, 0, 3).removeO()).coeff(d, 2))
assert sp.simplify(c1b - sp.sqrt(k)*al/g0) == 0 and c1b.is_negative
print("D. pole behind the observer: c_1 =", c1b, "< 0")
print("\nALL CHECKS PASSED.")
