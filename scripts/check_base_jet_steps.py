"""Every step of the base two-jet, in the form needed for a written proof.

Produces, in order:
  (1) the radial null condition of g and its ingoing root,
  (2) d log(t_o/t)/dr' in closed form,
  (3) log(t_o/t) and -(1/2) log g00 as series in r',
  (4) log(1+z) as a series in r', and the cancellation of the quadratic term,
  (5) the same in the comoving distance u = nu gamma', with r' = nu sin(u/nu),
  (6) z(u), then u(z),
  (7) the comparison with the cosmographic series: the comoving arc has q = 0, j = 2,
  (8) the optical base distance D_M = r'/sqrt(g00), the base of the theorem: q_base = 0 and
      j_base = k - 1.
"""
import sympy as sp

t, r, nu, k, u, z = sp.symbols("t r nu k u z", positive=True)
to = sp.Symbol("t_o", positive=True)

b = sp.sqrt(1 - r**2/nu**2)
g00 = 1 + 2*nu**2*(b - 1)

print("=" * 86)
print("(1) radial null condition and its ingoing root")
print("=" * 86)
y = sp.Symbol("y")                       # y = dr'/dt at t = t_o = 1
quad = g00 - (2*r/b)*y - y**2/b**2
print(f"  g00 - (2r'/b) y - y^2/b^2 = 0,   y = dr'/dt   (at t = t_o)")
roots = sp.solve(sp.Eq(quad, 0), y)
ing = [R for R in roots if sp.N(R.subs({r: sp.Rational(1,10), nu: sp.Rational(4,5)})) < 0][0]
ing = sp.simplify(ing)
print(f"  ingoing root:  dr'/dt = {ing}")
F = sp.simplify(-1/ing)
print(f"  hence  -dt/t evaluated per dr':  F(r') := -1/(dr'/dt) = {F}")
print(f"  simplified:    F(r') = {sp.simplify(sp.radsimp(F))}")

print()
print("=" * 86)
print("(2)-(3) the two pieces of the redshift")
print("=" * 86)
N = 6
Fser = sp.series(F, r, 0, N).removeO()
xi = sp.integrate(Fser, r)
print(f"  F(r') = {sp.expand(Fser)}")
print(f"  log(t_o/t) = int_0^r' F = {sp.expand(xi)}")
half = sp.series(-sp.log(g00)/2, r, 0, N).removeO()
print(f"  -(1/2) log g00 = {sp.expand(half)}")

print()
print("=" * 86)
print("(4) log(1+z), and the cancellation")
print("=" * 86)
lnz = sp.expand(sp.series(xi + half, r, 0, N).removeO())
print(f"  log(1+z) = {lnz}")
print(f"  coefficient of r'^2 : {sp.simplify(lnz.coeff(r, 2))}   <- the shift and g00 cancel")

print()
print("=" * 86)
print("(5)-(6) in the comoving distance u = nu gamma'")
print("=" * 86)
lnz_u = sp.simplify(sp.series(lnz.subs(r, nu*sp.sin(u/nu)), u, 0, 5).removeO())
print(f"  r' = nu sin(u/nu)  =>  log(1+z) = {sp.expand(lnz_u)}")
assert sp.simplify(sp.expand(lnz_u) - (u + u**3/3)) == 0, "log(1+z) != u + u^3/3"
Z = sp.expand(sp.series(sp.exp(lnz_u) - 1, u, 0, 4).removeO())
print(f"  z(u) = {Z}")
a1, a2, a3 = sp.symbols("a1 a2 a3")
ans = a1*z + a2*z**2 + a3*z**3
cf = [sp.simplify(Z.coeff(u, i)) for i in range(1, 4)]
cmp_ = sp.expand(sp.series(sum(cf[i]*ans**(i+1) for i in range(3)), z, 0, 4).removeO())
sol = sp.solve([cmp_.coeff(z, 1) - 1, cmp_.coeff(z, 2), cmp_.coeff(z, 3)], [a1, a2, a3], dict=True)[0]
print(f"  u(z) = {sp.simplify(sol[a1])} z + ({sp.simplify(sol[a2])}) z^2 + ({sp.simplify(sol[a3])}) z^3")

print()
print("=" * 86)
print("(7) comparison with the cosmographic series")
print("=" * 86)
q0, j0, x = sp.symbols("q_0 j_0 x")
aa = 1 + x - q0*x**2/2 + j0*x**3/6
inv = sp.series(1/aa, x, 0, 4).removeO()
ux = -sp.integrate(inv, (x, 0, x))
w = sp.Symbol("w")
zw, uw = sp.expand(sp.simplify(1/aa.subs(x, -w) - 1)), sp.expand(ux.subs(x, -w))
zw = sp.expand(sp.series(zw, w, 0, 4).removeO())
c2s, c3s = sp.symbols("c2s c3s")
wz = z + c2s*z**2 + c3s*z**3
cc = sp.expand(sp.series(zw.subs(w, wz), z, 0, 4).removeO())
s2 = sp.solve([cc.coeff(z, 2), cc.coeff(z, 3)], [c2s, c3s], dict=True)[0]
uz = sp.expand(sp.series(uw.subs(w, z + s2[c2s]*z**2 + s2[c3s]*z**3), z, 0, 4).removeO())
print(f"  u(z) = z + ({sp.factor(sp.simplify(uz.coeff(z,2)))}) z^2 + ({sp.factor(sp.simplify(uz.coeff(z,3)))}) z^3")
qb = sp.solve(sp.Eq(sp.simplify(uz.coeff(z, 2)), sp.simplify(sol[a2])), q0)[0]
jb = sp.solve(sp.Eq(sp.simplify(uz.coeff(z, 3)).subs(q0, qb), sp.simplify(sol[a3])), j0)[0]
print(f"\n  matching:  q_base = {qb},   j_base = {jb}     (independent of k)")
assert sp.simplify(qb) == 0 and sp.simplify(jb) == 2, "the arc does not give q = 0, j = 2"
assert sp.simplify(sol[a1] - 1) == 0 and sp.simplify(sol[a2] + sp.Rational(1,2)) == 0 \
       and sp.simplify(sol[a3]) == 0, "the arc is not z - z^2/2 + 0 z^3"
print("  [asserts: log(1+z) = u + u^3/3, arc u(z) = z - z^2/2 + 0 z^3, q=0, j=2]")

print()
print("=" * 86)
print("(8) the optical base distance D_M = r'/sqrt(g00)")
print("=" * 86)
rp_u = nu*sp.sin(u/nu)
DMu = sp.series(rp_u/sp.sqrt(g00.subs(r, rp_u)), u, 0, 4).removeO()
u_of_z = sol[a1]*z + sol[a2]*z**2 + sol[a3]*z**3
DMz = sp.expand(sp.series(sp.expand(DMu).subs(u, u_of_z), z, 0, 4).removeO())
print(f"  D_M(z) = {sp.collect(sp.simplify(DMz), z)}")
kk = sp.Symbol("k", positive=True)
assert sp.simplify((DMz - (z - z**2/2 + (sp.Rational(1, 2) - kk/6)*z**3)).subs(nu, 1/sp.sqrt(kk))) == 0
qM = sp.solve(sp.Eq(sp.simplify(uz.coeff(z, 2)), DMz.coeff(z, 2)), q0)[0]
jM = sp.solve(sp.Eq(sp.simplify(uz.coeff(z, 3)).subs(q0, qM), DMz.coeff(z, 3)), j0)[0]
jM = sp.simplify(jM.subs(nu, 1/sp.sqrt(kk)))
print(f"  matching:  q_base = {qM},   j_base = {jM}")
assert sp.simplify(qM) == 0 and sp.simplify(jM - (kk - 1)) == 0
print("  [asserts: D_M = z - z^2/2 + (1/2 - k/6) z^3, q_base = 0, j_base = k - 1]")
print()
print("ALL CHECKS PASSED.")
