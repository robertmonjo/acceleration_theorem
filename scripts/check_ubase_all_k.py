"""Is the comoving arc u(z) = z - z^2/2 + 0 z^3 really k-independent, with u = nu gamma'?

The expansion of the arc d(z) is stated "for every k".  The base distance of the theorem is the
optical one, D_M = r'/sqrt(g00), with j_base = k - 1 (check_optical_base.py); the arc has j = 2.  Series reversion done with
sympy's own machinery, not by hand.
"""
import sympy as sp

r, gam, nu, k, z = sp.symbols("r gamma nu k z", positive=True)

# exact redshift chain (homothety), t_o = 1
bb = sp.sqrt(1 - r**2/nu**2)
A = 2*nu**2*(bb - 1) + 1
y = sp.Symbol("y")
roots = sp.solve(sp.Eq(A + 2*(-r/bb)*y + (-1/bb**2)*y**2, 0), y)
inc = [R for R in roots if sp.N(R.subs({r: sp.Rational(1,10), nu: sp.Rational(4,5)})) < 0][0]
xiF = sp.integrate(sp.series(sp.simplify(-1/inc), r, 0, 8).removeO(), r)
lnz = sp.series(xiF - sp.log(A)/2, r, 0, 8).removeO()

# in the comoving distance u = nu gamma', with r' = nu sin gamma'  =>  gamma' = u/nu
u = sp.Symbol("u", positive=True)
rp_of_u = nu*sp.sin(u/nu)
Z = sp.series(sp.exp(lnz.subs(r, rp_of_u)) - 1, u, 0, 5).removeO()      # z(u)
print("=" * 84)
print("A. z as a series in u = nu gamma'")
print("=" * 84)
for i in range(1, 5):
    print(f"  coefficient of u^{i}: {sp.simplify(sp.expand(Z.coeff(u, i)))}")

print()
print("=" * 84)
print("B. reversion: u as a series in z")
print("=" * 84)
# reversion by solving order by order
U = sp.Symbol("U")
coeffs = [sp.simplify(Z.coeff(u, i)) for i in range(1, 5)]
a1, a2, a3 = sp.symbols("a1 a2 a3")
ansatz = a1*z + a2*z**2 + a3*z**3
comp = sp.series(sum(coeffs[i]*ansatz**(i+1) for i in range(3)), z, 0, 4).removeO()
sol = sp.solve([sp.expand(comp).coeff(z, 1) - 1,
                sp.expand(comp).coeff(z, 2),
                sp.expand(comp).coeff(z, 3)], [a1, a2, a3], dict=True)[0]
ub = sp.simplify(sol[a1])*z + sp.simplify(sol[a2])*z**2 + sp.simplify(sol[a3])*z**3
print(f"  u_base(z) = {sp.nsimplify(sp.simplify(sp.expand(ub)))}")
for nm, val in [("z", sol[a1]), ("z^2", sol[a2]), ("z^3", sol[a3])]:
    v = sp.simplify(val)
    print(f"     coefficient of {nm:<4}: {v}      depends on k? "
          f"{'YES' if nu in v.free_symbols else 'no'}")

print()
print("=" * 84)
print("C. verdict")
print("=" * 84)
target = z - z**2/2
d = sp.simplify(sp.expand(ub - target))
print(f"  u(z) - (z - z^2/2 + 0 z^3) = {d}")
print(f"  identically zero for every k? {'YES' if d == 0 else 'NO'}")
assert sp.simplify(sol[a1] - 1) == 0, "the coefficient of z is not 1"
assert sp.simplify(sol[a2] + sp.Rational(1,2)) == 0, "the coefficient of z^2 is not -1/2"
assert sp.simplify(sol[a3]) == 0, "the coefficient of z^3 is not zero"
assert d == 0
print("  [asserts: coefficients 1, -1/2, 0, independent of k]")
if d != 0:
    print(f"  at k = 1 (nu = 1): {sp.simplify(d.subs(nu, 1))}")
