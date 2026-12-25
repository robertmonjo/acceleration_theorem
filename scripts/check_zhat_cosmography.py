"""The base distance in the normalised redshift zhat = z/(1+z), and the symmetry it reveals.

Writing the distance in zhat instead of z is usually presented as a convergence device,
since zhat stays in [0,1) while z is unbounded (Zhang, Li and Xia, EPJC 77 (2017) 434).  Here it does something else.  The substitution z -> zhat is conjugate
to a sign change, because

    zhat = z/(1+z)   <=>   sigma(z) := -z/(1+z) = -zhat ,     1 + sigma(z) = 1/(1+z) ,

and sigma is an involution.  Since 1+z is the ratio of scale factors at reception and emission,
1 + sigma(z) = 1/(1+z) is the exchange of emitter and observer.  The base distance turns out to be
odd under it, exactly, and the exchange is broken by the radial identification in a way that
isolates c_1.
"""
import sympy as sp

z, y, x, r, nu = sp.symbols("z zhat x r nu", positive=True)
q0, j0 = sp.symbols("q_0 j_0", real=True)
ORDER = 8


def base_series(order=ORDER):
    """d_base as a series in z, from the exact redshift chain of the reconstruction."""
    b = sp.sqrt(1 - r**2/nu**2)
    A = 2*nu**2*(b - 1) + 1
    w = sp.Symbol("w")
    roots = sp.solve(sp.Eq(A + 2*(-r/b)*w + (-1/b**2)*w**2, 0), w)
    inc = [R for R in roots if sp.N(R.subs({r: sp.Rational(1, 10), nu: sp.Rational(4, 5)})) < 0][0]
    xiF = sp.integrate(sp.series(sp.simplify(-1/inc), r, 0, order + 4).removeO(), r)
    lnz = sp.series(xiF - sp.log(A)/2, r, 0, order + 4).removeO()
    d = sp.Symbol("d", positive=True)
    Z = sp.series(sp.exp(lnz.subs(r, nu*sp.sin(d/nu))) - 1, d, 0, order).removeO()
    co = [sp.simplify(Z.coeff(d, i)) for i in range(1, order)]
    a = sp.symbols("a1:%d" % order)
    ans = sum(a[i]*z**(i + 1) for i in range(order - 1))
    comp = sp.expand(sp.series(sum(co[i]*ans**(i + 1) for i in range(order - 1)), z, 0, order).removeO())
    sol = sp.solve([comp.coeff(z, 1) - 1] + [comp.coeff(z, m) for m in range(2, order)],
                   list(a), dict=True)[0]
    return [sp.simplify(sol[a[i]]) for i in range(order - 1)]


def sigma(e):
    """The involution sigma(z) = -z/(1+z), applied to a series argument."""
    return -e/(1 + e)


print("=" * 92)
print("A. the substitution is an involution, and it exchanges emitter and observer")
print("=" * 92)
print(f"  sigma(z)        = {sp.simplify(sigma(z))}          = -zhat   with zhat = z/(1+z)")
print(f"  sigma(sigma(z)) = {sp.simplify(sigma(sigma(z)))}")
assert sp.simplify(sigma(sigma(z)) - z) == 0
print(f"  1 + sigma(z)    = {sp.simplify(1 + sigma(z))}")
assert sp.simplify((1 + sigma(z)) - 1/(1 + z)) == 0
print("  Since 1+z is the ratio of scale factors at reception and emission, sigma inverts that")
print("  ratio: it is the exchange of the two ends of the null geodesic.")

print()
print("=" * 92)
print("B. the base coefficients in z and in zhat")
print("=" * 92)
c = base_series()
kk = sp.Symbol("k", positive=True)


def ink(e):
    return sp.nsimplify(sp.simplify(e.subs(nu, 1/sp.sqrt(kk))))


dz = sum(c[i]*z**(i + 1) for i in range(len(c)))
dy = sp.expand(sp.series(dz.subs(z, y/(1 - y)), y, 0, len(c) + 1).removeO())
print(f"  {'n':>3} | {'coefficient in z':>26} | {'coefficient in zhat':>26} | ratio")
ok = True
for i in range(1, len(c) + 1):
    az, ay = ink(c[i - 1]), ink(dy.coeff(y, i))
    ratio = "--" if az == 0 else sp.nsimplify(sp.simplify(ay/az))
    print(f"  {i:>3} | {str(az):>26} | {str(ay):>26} | {ratio}")
    if az != 0:
        ok = ok and sp.simplify(ay - (-1)**(i + 1)*az) == 0
assert ok, "the zhat coefficients are not the z coefficients with alternating signs"
print()
print("  Every coefficient in zhat is the coefficient in z times (-1)^(n+1): odd orders unchanged,")
print("  even orders reversed.  That is exactly the statement that follows.")

print()
print("=" * 92)
print("C. the base distance is odd under the exchange")
print("=" * 92)
lhs = sp.expand(sp.series(dz.subs(z, sigma(z)), z, 0, len(c) + 1).removeO())
print(f"  d_base(sigma(z)) + d_base(z) = {sp.simplify(sp.expand(lhs + dz))}   through z^{len(c)}")
assert sp.simplify(sp.expand(lhs + dz)) == 0, "the base distance is not odd under sigma"
print("  identically zero, for every k, through the computed order:")
print()
print("      d_base(-z/(1+z)) = -d_base(z) .")

print()
print("=" * 92)
print("D. what the symmetry costs a general cosmographic series")
print("=" * 92)
a4 = sp.Symbol("a_4")
gen = (z - (1 + q0)/2*z**2 + (2 + 4*q0 + 3*q0**2 - j0)/6*z**3 + a4*z**4)
defect = sp.expand(sp.series(gen.subs(z, sigma(z)), z, 0, 5).removeO() + gen)
for m in range(2, 5):
    cm = sp.simplify(defect.coeff(z, m))
    print(f"  order z^{m}: defect = {sp.nsimplify(cm)}"
          f"{'   (vanishes identically)' if cm == 0 else ''}")
print()
sol_q = sp.solve(sp.Eq(defect.coeff(z, 2), 0), q0)
print(f"  second order forces  q_0 = {sol_q}")
assert sol_q == [0]
print("  third order imposes nothing: odd orders are automatically symmetric.")
assert sp.simplify(defect.coeff(z, 3).subs(q0, 0)) == 0
sol_a4 = sp.solve(sp.Eq(defect.coeff(z, 4).subs({q0: 0, j0: 2}), 0), a4)
print(f"  fourth order, at q_0 = 0 and j_0 = 2, forces  a_4 = {sol_a4}")
assert sol_a4 == [sp.Rational(1, 4)]
print(f"  and the reconstruction has a_4 = {ink(c[3])}.")
assert sp.simplify(ink(c[3]) - sp.Rational(1, 4)) == 0
print()
print("  So the symmetry is not automatic: it selects q_0 = 0 at second order and, once j_0 = 2,")
print("  the quartic 1/4 at fourth order.  The reconstruction satisfies both without adjustment.")

print()
print("=" * 92)
print("E. the radial identification breaks it, and the defect is c_1")
print("=" * 92)
c1, c2, c3, c4 = sp.symbols("c_1 c_2 c_3 c_4", real=True)
d = sp.Symbol("d")
p = d + c1*d**2 + c2*d**3 + c3*d**4 + c4*d**5
odd_defect = sp.expand(p.subs(d, -d) + p)
print(f"  d_app(sigma z) + d_app(z) = p(-d) + p(d) = {sp.collect(odd_defect, d)}")
assert sp.simplify(odd_defect - (2*c1*d**2 + 2*c3*d**4)) == 0
print()
print("  Only the even coefficients of the identification survive; c_2 and c_4 cancel exactly.")
print("  The leading defect is 2 c_1 d_base^2, so")
print()
print("      q_app = -2 c_1 = - [coefficient of d_base^2 in d_app(sigma z) + d_app(z)] ,")
print()
print("  and apparent acceleration is precisely the failure of the emitter-observer exchange.")
print("  A C^2 identification at the observer has c_1 = 0 and restores the symmetry at this order.")

print()
print("=" * 92)
print("F. external check: the same comparator against the published luminosity-distance series")
print("=" * 92)
print("  The manuscript's eq:cosmog is the COMOVING distance; the literature usually writes the")
print("  LUMINOSITY distance, which for a flat comparator is d_L = (1+z) d_C.  The two therefore")
print("  cannot agree coefficient by coefficient, and the check is whether the conversion does.")
D, q, j, sn = sp.symbols("D q_0 j_0 s_0", real=True)
a = 1 + D - q*D**2/2 + j*D**3/6 + sn*D**4/24                 # H_0 = 1, a(0) = 1
zz = sp.series(1/a - 1, D, 0, 5).removeO()
dd = sp.series(-sp.integrate(sp.series(1/a, D, 0, 5).removeO(), D), D, 0, 5).removeO()
# invert z(D) to get D(z), then the comoving distance as a series in z
bcoef = sp.symbols("b1:5")
Dz = sum(bcoef[i]*z**(i + 1) for i in range(4))
sol = sp.solve([sp.expand(sp.series(zz.subs(D, Dz), z, 0, 5).removeO() - z).coeff(z, m)
                for m in range(1, 5)], list(bcoef), dict=True)[0]
Dz = Dz.subs(sol)
dC = sp.expand(sp.series(dd.subs(D, Dz), z, 0, 5).removeO())
print()
print("  comoving, from the definitions:")
for m in range(1, 5):
    print(f"      z^{m}:  {sp.nsimplify(sp.simplify(dC.coeff(z, m)))}")
assert sp.simplify(dC.coeff(z, 1) - 1) == 0
assert sp.simplify(dC.coeff(z, 2) + (1 + q)/2) == 0, "the quadratic disagrees with eq:cosmog"
assert sp.simplify(dC.coeff(z, 3) - (2 + 4*q + 3*q**2 - j)/6) == 0, "the cubic disagrees with eq:cosmog"
print("  the quadratic and the cubic are exactly eq:cosmog of the manuscript.")

dL = sp.expand(sp.series((1 + z)*dC, z, 0, 5).removeO())
lit = {2: (1 - q)/2,
       3: -(1 - q - 3*q**2 + j)/6,
       4: (2 - 2*q - 15*q**2 - 15*q**3 + 5*j + 10*q*j + sn)/24}
print()
print("  luminosity, d_L = (1+z) d_C, against the published coefficients:")
for m, want in lit.items():
    got = sp.simplify(dL.coeff(z, m))
    ok2 = sp.simplify(got - want) == 0
    print(f"      z^{m}:  {sp.nsimplify(got)}")
    print(f"            published  {sp.nsimplify(want)}    {'AGREE' if ok2 else 'DISAGREE'}")
    assert ok2, f"the luminosity coefficient at order {m} disagrees with the literature"
print()
print("  All three published coefficients are reproduced, including the quartic with the snap.")
print("  So eq:cosmog is right and simply expands a different distance from Eq. (7) of that paper.")
