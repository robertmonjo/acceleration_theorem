"""Is j = 2 consistent with a vanishing cubic term in the comoving arc u(z)?  Derived, not recalled.

The cubic coefficient of the comoving-distance series is (2 + 4q + 3q^2 - j)/6, not
(1 + q + 3q^2 - j)/6.  Here the comoving-distance cosmography is built from the definitions:

    a(t) = a_0[1 + H_0 D - q_0 H_0^2 D^2/2 + j_0 H_0^3 D^3/6 + ...],   D = t - t_0
    1 + z = a_0/a(t),        u = int dt/a   (comoving distance, H_0 = 1 units)
"""
import sympy as sp

x, z, q0, j0, w = sp.symbols("x z q_0 j_0 w")

print("=" * 84)
print("A. the comoving-distance series, derived")
print("=" * 84)
a = 1 + x - q0*x**2/2 + j0*x**3/6                 # x = H_0 (t - t_0), negative in the past
inv_a = sp.series(1/a, x, 0, 4).removeO()
zx = sp.simplify(sp.expand(inv_a - 1))            # z as a series in x
print(f"  1/a = {sp.expand(inv_a)}")
# comoving distance u = int_x^0 (1/a) dx'  =  -int_0^x
ux = sp.simplify(-sp.integrate(inv_a, (x, 0, x)))
print(f"  u(x) = {sp.expand(ux)}")

# rewrite in w = -x > 0 and invert z(w) -> w(z)
zw = sp.expand(zx.subs(x, -w))
uw = sp.expand(ux.subs(x, -w))
A_, B_ = sp.simplify(zw.coeff(w, 2)), sp.simplify(zw.coeff(w, 3))
C_ = sp.simplify(uw.coeff(w, 3))
print(f"\n  z(w) = w + ({A_}) w^2 + ({B_}) w^3")
print(f"  u(w) = w + ({sp.simplify(uw.coeff(w,2))}) w^2 + ({C_}) w^3")

c2s, c3s = sp.symbols("c2s c3s")
wz = z + c2s*z**2 + c3s*z**3
comp = sp.expand(sp.series(zw.subs(w, wz), z, 0, 4).removeO())
sol = sp.solve([comp.coeff(z, 2), comp.coeff(z, 3)], [c2s, c3s], dict=True)[0]
wz = z + sol[c2s]*z**2 + sol[c3s]*z**3
uz = sp.expand(sp.series(uw.subs(w, wz), z, 0, 4).removeO())
k2 = sp.simplify(uz.coeff(z, 2))
k3 = sp.simplify(sp.expand(uz.coeff(z, 3)))
print(f"\n  u(z) = z + ({k2}) z^2 + ({k3}) z^3")
print(f"  quadratic  = {sp.factor(k2)}          standard: -(1+q_0)/2")
print(f"  cubic      = {sp.factor(k3)}")
print(f"  is it (2 + 4q + 3q^2 - j)/6 ?  {sp.simplify(k3 - (2 + 4*q0 + 3*q0**2 - j0)/6) == 0}")
print(f"  is it (1 + q + 3q^2 - j)/6 ?   {sp.simplify(k3 - (1 + q0 + 3*q0**2 - j0)/6) == 0}"
      "    <- the wrong formula")

print()
print("=" * 84)
print("B. so what does a vanishing cubic mean at q_0 = 0?")
print("=" * 84)
sol_j = sp.solve(sp.Eq(k3.subs(q0, 0), 0), j0)
print(f"  u_base(z) = z - z^2/2 + 0 z^3  with q_0 = 0   =>   j_0 = {sol_j[0]}")
assert sp.simplify(k3 - (2 + 4*q0 + 3*q0**2 - j0)/6) == 0, "wrong cubic coefficient"
assert sp.simplify(sol_j[0] - 2) == 0, "j_0 != 2"
print(f"  and the quadratic at q_0 = 0 is {sp.simplify(k2.subs(q0, 0))}, matching -1/2.")

print()
print("=" * 84)
print("C. cross-check against the exact hyperconical chain")
print("=" * 84)
r, nu = sp.symbols("r nu", positive=True)
bb = sp.sqrt(1 - r**2/nu**2)
A = 2*nu**2*(bb - 1) + 1
y = sp.Symbol("y")
roots = sp.solve(sp.Eq(A + 2*(-r/bb)*y + (-1/bb**2)*y**2, 0), y)
inc = [R for R in roots if sp.N(R.subs({r: sp.Rational(1,10), nu: sp.Rational(4,5)})) < 0][0]
xiF = sp.integrate(sp.series(sp.simplify(-1/inc), r, 0, 8).removeO(), r)
lnz = sp.series(xiF - sp.log(A)/2, r, 0, 8).removeO()
u_ = sp.Symbol("u", positive=True)
Z = sp.series(sp.exp(lnz.subs(r, nu*sp.sin(u_/nu))) - 1, u_, 0, 5).removeO()
a1, a2, a3 = sp.symbols("a1 a2 a3")
ans = a1*z + a2*z**2 + a3*z**3
cf = [sp.simplify(Z.coeff(u_, i)) for i in range(1, 5)]
cmp_ = sp.expand(sp.series(sum(cf[i]*ans**(i+1) for i in range(3)), z, 0, 4).removeO())
s2 = sp.solve([cmp_.coeff(z, 1) - 1, cmp_.coeff(z, 2), cmp_.coeff(z, 3)], [a1, a2, a3], dict=True)[0]
print(f"  exact model:  u_base(z) = {sp.simplify(s2[a1])} z + ({sp.simplify(s2[a2])}) z^2 + ({sp.simplify(s2[a3])}) z^3")
qb = sp.solve(sp.Eq(k2, sp.simplify(s2[a2])), q0)[0]
jb = sp.solve(sp.Eq(k3.subs(q0, qb), sp.simplify(s2[a3])), j0)[0]
print(f"  reading it off:  q_base = {qb},  j_base = {jb}")
assert sp.simplify(qb) == 0 and sp.simplify(jb) == 2, "the exact chain does not give q=0, j=2"
print("  [asserts: cubic coef = (2+4q+3q^2-j)/6, j_base = 2 by both routes]")

print()
print("=" * 84)
print("D. verdict")
print("=" * 84)
print("  For the comoving arc, q = 0 and j = 2, consistent with the vanishing cubic: the")
print("  comoving distance carries (2 + 4q + 3q^2 - j)/6, and not (1 + q + 3q^2 - j)/6.")
print("  The same dictionary applied to the optical base D_M(z) = z - z^2/2 + (1/2 - k/6) z^3")
print("  gives q_base = 0 and j_base = k - 1 (check_optical_base.py).")
