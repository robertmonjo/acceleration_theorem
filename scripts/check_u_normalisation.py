"""Which normalisation of the comoving arc reproduces d(z) = z - z^2/2 + 0 z^3 for every k?

Two candidates are u = sqrt(k) gamma' and u = nu gamma'.  The comoving radial element of the
reconstruction is dr'/b, and with r' = nu sin gamma' and b = cos gamma' this integrates to
nu gamma' = gamma'/sqrt(k).  So the two differ by a factor k.  This settles it against the exact
redshift, using the chain of check_redshift.py: 1 + z = t_o/(t_e sqrt(A_e)).
"""
import sympy as sp

r, gam, nu, k, z = sp.symbols("r gamma nu k z", positive=True)

# ---- exact redshift chain (homothety), t_o = 1
bb = sp.sqrt(1 - r**2/nu**2)
A = 2*nu**2*(bb - 1) + 1
y = sp.Symbol("y")
roots = sp.solve(sp.Eq(A + 2*(-r/bb)*y + (-1/bb**2)*y**2, 0), y)
inc = [R for R in roots if sp.N(R.subs({r: sp.Rational(1,10), nu: sp.Rational(4,5)})) < 0][0]
xiF = sp.integrate(sp.series(sp.simplify(-1/inc), r, 0, 7).removeO(), r)      # ln(t_o/t)
lnz = sp.series(xiF - sp.log(A)/2, r, 0, 7).removeO()                         # ln(1+z)

print("=" * 88)
print("A. the comoving radial element")
print("=" * 88)
rp = nu*sp.sin(gam)
print(f"  r' = nu sin(gamma'),  b = cos(gamma')  =>  dr'/b = {sp.simplify(sp.diff(rp, gam)/sp.cos(gam))} dgamma'")
print(f"  hence the comoving distance is nu gamma' = gamma'/sqrt(k), NOT sqrt(k) gamma'.")

print()
print("=" * 88)
print("B. which one gives d(z) = z - z^2/2 + 0 z^3 ?")
print("=" * 88)
lnz_g = sp.series(lnz.subs(r, rp), gam, 0, 5).removeO()          # ln(1+z) in gamma'
# invert to gamma'(z)
zz = sp.Symbol("z", positive=True)
ser = sp.series(sp.exp(lnz_g) - 1, gam, 0, 5).removeO()          # z(gamma')
gam_of_z = sp.Symbol("g0")
inv = sp.series(sp.solve(sp.Eq(zz, ser.subs(gam, gam_of_z)).rewrite(sp.Add), gam_of_z)[0], zz, 0, 4) \
      if False else None
# invert by series reversion instead
coeffs = [sp.simplify(ser.coeff(gam, i)) for i in range(1, 5)]
g_of_z = zz/coeffs[0]
for _ in range(4):
    g_of_z = sp.series(zz/coeffs[0] - sum(coeffs[i]*g_of_z**(i+1) for i in range(1, 4))/coeffs[0],
                       zz, 0, 4).removeO()
for nm, fac in [("u = gamma'/sqrt(k)  (the comoving distance)", 1/sp.sqrt(k)),
                ("u = sqrt(k) gamma'  (the alternative)", sp.sqrt(k))]:
    u = sp.simplify(sp.expand(fac*g_of_z).subs(nu, 1/sp.sqrt(k)))
    u1 = sp.simplify(sp.series(u.subs(k, 1), zz, 0, 4).removeO())
    print(f"\n  {nm}")
    print(f"     at k = 1:  u(z) = {sp.nsimplify(u1)}")
    print(f"     target  :  u(z) = z - z^2/2 + 0 z^3")
    match1 = sp.simplify(u1 - (zz - zz**2/2)) == 0
    print(f"     match at k=1: {match1}")
    ug = sp.simplify(sp.expand(u))
    two = sp.nsimplify(sp.series(ug, zz, 0, 3).removeO())
    print(f"     general k, first two terms: {two}")
    assert match1                                         # at k = 1 the two coincide
    if fac == 1/sp.sqrt(k):
        assert sp.simplify(two - (zz - zz**2/2)) == 0     # normalised for every k
    else:
        assert sp.simplify(two - k*(zz - zz**2/2)) == 0   # off by the factor k

print()
print("=" * 88)
print("C. reading")
print("=" * 88)
print("  At k = 1 the two coincide, so nothing in the k=1 statements is affected.  Away from k=1")
print("  they differ by a factor k, and only one of them is the comoving distance of the")
print("  reconstruction.  The normalisation that makes u(z) start at z for every k is the one to")
print("  keep, since u is introduced as a distance whose leading term defines the Hubble law.")
print()
print("ALL CHECKS PASSED.")
