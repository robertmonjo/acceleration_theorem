# -*- coding: utf-8 -*-
"""Where does  d_base(z) = z - z^2/2 + 0*z^3 + z^4/4 + (k/24 - 1/4) z^5 + O(z^6)  come from?

The exact chain of theorem.tex, with k kept symbolic:

    r' = nu sin(g) ,  b = cos(g) ,  g00 = 1 + 2(b-1)/k ,  nu^2 = 1/k
    g00 + r'^2 = 1 - (1 - cos g)^2 / k                      <- identity that simplifies all
    -d log t / dg = nu / ( r' + sqrt(g00 + r'^2) )          <- eq:nullslope in the angle
    log(1+z) = log(1/t) - (1/2) log g00                     <- eq (1+z) = t_0/(t_e sqrt(A_e))
    d = nu g                                              <- eq:ddef

Checked here: (a) the g00 + r'^2 identity, (b) that the cubic term vanishes for every k,
(c) that the first k dependence shows up at z^5, and (d) the published coefficients.
"""
import sympy as sp

g, k, z = sp.symbols("gamma k z", positive=True)
N = 8                                    # working order
nu = 1 / sp.sqrt(k)

b = sp.cos(g)
g00 = 1 + 2 * (b - 1) / k
rp = nu * sp.sin(g)

print("=" * 78)
print("g00) The identity that makes the whole chain tractable")
print("=" * 78)
lhs = sp.simplify(g00 + rp**2)
rhs = 1 - (1 - sp.cos(g))**2 / k
print("   g00 + r'^2            =", sp.simplify(lhs))
print("   1 - (1-cos g)^2/k   =", sp.simplify(rhs))
assert sp.simplify(lhs - rhs) == 0
print("   => equal. The radicand is 1 - (1-cos g)^2/k .")

print("\n" + "=" * 78)
print("B) Integrate eq:nullslope in the angle, then add g00")
print("=" * 78)
integrand = nu / (rp + sp.sqrt(sp.simplify(g00 + rp**2)))
ser = sp.series(integrand, g, 0, N).removeO()
log_inv_t = sp.integrate(sp.expand(ser), g)          # log(1/t), t_0 = 1
print("   log(1/t) =", sp.nsimplify(sp.expand(log_inv_t.subs(k, 1))), "   [at k=1]")

log1pz = sp.series(log_inv_t - sp.Rational(1, 2) * sp.log(g00), g, 0, N).removeO()
log1pz = sp.expand(sp.simplify(log1pz))
print("   log(1+z) =", sp.collect(log1pz, g))

# in the comoving distance: g = sqrt(k) d
d = sp.symbols("d", positive=True)
log1pz_d = sp.expand(sp.simplify(log1pz.subs(g, sp.sqrt(k) * d)))
print("   in d     =", sp.collect(sp.nsimplify(log1pz_d), d))
c3 = sp.simplify(log1pz_d.coeff(d, 3))
print("   coefficient of d^3 =", c3, "  <- must be 1/3 and free of k")
assert sp.simplify(c3 - sp.Rational(1, 3)) == 0
assert sp.simplify(log1pz_d.coeff(d, 2)) == 0, "no d^2 term"
assert sp.simplify(log1pz_d.coeff(d, 4)) == 0, "no d^4 term"

print("\n" + "=" * 78)
print("C) Invert: z(d) and then d(z)")
print("=" * 78)
z_of_d = sp.series(sp.exp(log1pz_d) - 1, d, 0, 6).removeO()
print("   z(d) =", sp.collect(sp.expand(z_of_d), d))

# series inversion term by term
a = sp.symbols("a1:6")
dz = sum(a[i] * z**(i + 1) for i in range(5))
eq = sp.expand(sp.series(z_of_d.subs(d, dz), z, 0, 6).removeO() - z)
sol = sp.solve([sp.expand(eq).coeff(z, i + 1) for i in range(5)], a, dict=True)[0]
d_of_z = sp.expand(sum(sp.simplify(sol[a[i]]) * z**(i + 1) for i in range(5)))
print("   d(z) =", sp.collect(sp.nsimplify(d_of_z), z))

print("\n" + "=" * 78)
print("D) Against the equation published in theorem.tex")
print("=" * 78)
PUB = z - z**2 / 2 + 0 * z**3 + z**4 / 4 + (k / 24 - sp.Rational(1, 4)) * z**5
print("   published :", sp.collect(PUB, z))
diff = sp.simplify(sp.expand(d_of_z - PUB))
print("   difference:", diff)
for i in range(1, 6):
    ci, pi = sp.simplify(d_of_z.coeff(z, i)), sp.simplify(PUB.coeff(z, i))
    print("     z^%d : derived %-18s published %-18s %s"
          % (i, ci, pi, "ok" if sp.simplify(ci - pi) == 0 else "*** DIFEREIX ***"))
assert diff == 0, "the published equation does not match the derived one"

print("\n" + "=" * 78)
print("E) The two things the equation says that matter")
print("=" * 78)
print("   1. The coefficient of z^3 is ZERO for every k.")
assert sp.simplify(d_of_z.coeff(z, 3)) == 0
print("      With d(z) = z + B_2 z^2 + B_3 z^3, the comparator gives")
print("      q = -2B_2 - 1 = 0  and  j = 12B_2^2 + 4B_2 - 6B_3 + 1 = 2 , for every k.")
B2, B3 = d_of_z.coeff(z, 2), d_of_z.coeff(z, 3)
qb = sp.simplify(-2 * B2 - 1)
jb = sp.simplify(12 * B2**2 + 4 * B2 - 6 * B3 + 1)
print("      verified: q_base =", qb, ", j_base =", jb)
assert qb == 0 and jb == 2
print("   2. Curvature does NOT appear until z^5.")
for i in range(1, 5):
    assert sp.simplify(sp.diff(d_of_z.coeff(z, i), k)) == 0, i
assert sp.simplify(sp.diff(d_of_z.coeff(z, 5), k)) == sp.Rational(1, 24)
print("      z^1..z^4 do not depend on k; d/dk of the z^5 coefficient = 1/24.")
print("      So the 2-jet of the comparator is free of k, and k enters only at fifth order.")
print("\nALL CHECKS PASSED: the published equation is correct.")
