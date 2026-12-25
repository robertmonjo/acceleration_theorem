"""How far does the k-independence of d_base(z) reach, and where does the series first feel k?

check_ubase_all_k.py establishes the three coefficients that the manuscript displays: 1, -1/2 and 0,
none of them depending on k.  Here the same chain is carried two orders further, to locate the
quartic term hidden inside the O(z^4) remainder and to find the first coefficient that does depend
on k.  With k = nu^{-2} the quintic coefficient is k/24 - 1/4.
"""
import sympy as sp

r, nu, z = sp.symbols("r nu z", positive=True)
b = sp.sqrt(1 - r**2/nu**2)
A = 2*nu**2*(b - 1) + 1
y = sp.Symbol("y")
roots = sp.solve(sp.Eq(A + 2*(-r/b)*y + (-1/b**2)*y**2, 0), y)
inc = [R for R in roots if sp.N(R.subs({r: sp.Rational(1, 10), nu: sp.Rational(4, 5)})) < 0][0]
xiF = sp.integrate(sp.series(sp.simplify(-1/inc), r, 0, 10).removeO(), r)
lnz = sp.series(xiF - sp.log(A)/2, r, 0, 10).removeO()

d = sp.Symbol("d", positive=True)
Z = sp.series(sp.exp(lnz.subs(r, nu*sp.sin(d/nu))) - 1, d, 0, 7).removeO()
co = [sp.simplify(Z.coeff(d, i)) for i in range(1, 7)]

print("=" * 84)
print("A. the redshift as a series in the comoving distance d = nu gamma'")
print("=" * 84)
for i, c in enumerate(co, 1):
    print(f"  d^{i}: {sp.nsimplify(c)}      k-dependent? {'YES' if nu in c.free_symbols else 'no'}")

a = sp.symbols("a1:6")
ans = sum(a[i]*z**(i + 1) for i in range(5))
comp = sp.expand(sp.series(sum(co[i]*ans**(i + 1) for i in range(5)), z, 0, 6).removeO())
sol = sp.solve([comp.coeff(z, 1) - 1] + [comp.coeff(z, j) for j in range(2, 6)], list(a), dict=True)[0]
c = [sp.simplify(sol[a[i]]) for i in range(5)]

print()
print("=" * 84)
print("B. reversion: the comoving distance as a series in the redshift")
print("=" * 84)
for i, v in enumerate(c, 1):
    print(f"  z^{i}: {sp.nsimplify(sp.simplify(v.subs(nu, 1/sp.sqrt(sp.Symbol('k', positive=True)))))}"
          f"      k-dependent? {'YES' if nu in v.free_symbols else 'no'}")

assert sp.simplify(c[0] - 1) == 0, "the linear coefficient is not 1"
assert sp.simplify(c[1] + sp.Rational(1, 2)) == 0, "the quadratic coefficient is not -1/2"
assert c[2] == 0, "the cubic coefficient does not vanish"
assert sp.simplify(c[3] - sp.Rational(1, 4)) == 0, "the quartic coefficient is not 1/4"
assert nu not in c[0].free_symbols and nu not in c[1].free_symbols, "k leaks into the first two orders"
assert nu not in c[2].free_symbols and nu not in c[3].free_symbols, "k leaks below fifth order"
assert nu in c[4].free_symbols, "the quintic coefficient was expected to depend on k"
kk = sp.Symbol("k", positive=True)
assert sp.simplify(c[4].subs(nu, 1/sp.sqrt(kk)) - (kk/24 - sp.Rational(1, 4))) == 0

print()
print("=" * 84)
print("C. verdict")
print("=" * 84)
print("  d_base(z) = z - z^2/2 + 0 z^3 + z^4/4 + (k/24 - 1/4) z^5 + O(z^6)")
print("  The cubic vanishes identically, which is j = 2 at q = 0 for the comoving arc; the base")
print("  distance of the theorem, D_M = d + (1/2 - k/6) d^3, has j_base = k - 1.")
print("  The series does not terminate: the remainder O(z^4) of the manuscript contains z^4/4.")
print("  k-independence holds through the quartic and fails at the quintic, where the")
print("  coefficient is k/24 - 1/4.")
