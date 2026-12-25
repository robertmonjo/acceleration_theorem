"""What principle fixes c_1?  Regularity of the map at the position of the observer.

The radial map defines Phi: R^3 -> R^3,  Phi(x) = F(|x|) x/|x| = h(|x|) x  with h := F/gamma.
If h'(0) != 0 then Phi carries a |x| x term, which is C^1 but NOT C^2 at the origin.
And c_1 = h'(0) is exactly the coefficient that fixes q_app = q_base - 2 c_1/nu.

Part 3 computes the inferred two-jet directly from the metric, with the optical base distance
D_M = r'/sqrt(g00) magnified by F(d)/d, and checks it against the jet lemma
q_app = -2c_1, j_app = k - 1 - 2c_1 + 12c_1^2 - 6c_2 (c_1, c_2 in the arc d = nu gamma).
"""
import sympy as sp

g = sp.Symbol('gamma', positive=True)
G = sp.Symbol('gamma_max', positive=True)

print("=" * 78)
print("1) c_1 for the classical azimuthal projections (all ODD in gamma)")
print("=" * 78)
print(f"{'projection':<34}{'F(gamma)':<22}{'c_1':>8}{'c_2':>10}{'surject.':>10}")
cands = [
    ("equidistant",              g,                       "no"),
    ("gnomonic (hemisphere)",    sp.tan(g),               "yes"),
    ("stereographic",            2 * sp.tan(g / 2),       "yes"),
    ("equal-area (Lambert)",     2 * sp.sin(g / 2),       "no"),
    ("f1 of the PRD (p=1,gmax=pi)", g / (1 - g / sp.pi),  "yes"),
    ("f2 of the PRD (p=1/2,pi/2)", g / sp.sqrt(1 - 2 * g / sp.pi), "yes"),
]
for name, F, surj in cands:
    s = sp.series(F / g, g, 0, 3).removeO()
    c1, c2 = sp.simplify(s.coeff(g, 1)), sp.simplify(s.coeff(g, 2))
    odd = sp.simplify(F.subs(g, -g) + F) == 0
    print(f"{name:<34}{str(F):<22}{str(c1):>8}{str(c2):>10}{surj:>10}   odd={odd}")
    if name.startswith("f"):
        assert not odd and sp.simplify(c1 - 1/sp.pi) == 0     # the PRD maps: c_1 = 1/pi
    else:
        assert odd and c1 == 0                                 # odd maps: c_1 = 0

print()
print("=" * 78)
print("2) the regularity statement")
print("=" * 78)
x, y, zc = sp.symbols('x y z', real=True)
rad = sp.sqrt(x**2 + y**2 + zc**2)
for lbl, h in [("h = 1  (c_1 = 0)", sp.Integer(1)),
               ("h = 1 + rad    (c_1 = 1)", 1 + rad)]:
    comp = h * x
    d1 = sp.simplify(sp.diff(comp, x))
    d2 = sp.simplify(sp.diff(comp, x, 2))
    lim1 = sp.limit(d1.subs({y: 0, zc: 0}), x, 0, '+')
    lim2p = sp.limit(d2.subs({y: 0, zc: 0}), x, 0, '+')
    lim2m = sp.limit(d2.subs({y: 0, zc: 0}), x, 0, '-')
    print(f"  {lbl}:  Phi_x = {comp}")
    print(f"     d/dx  -> {lim1}    d2/dx2: right {lim2p}, left {lim2m}",
          "  <- NO C^2" if lim2p != lim2m else "  <- C^2 ok")
    assert lim1 == 1
    c1_here = 0 if h == 1 else 1
    assert lim2p - lim2m == 4*c1_here                          # the jump is 4 c_1
print()
print("  => Phi is C^2 at the observer if and only if h'(0) = 0, that is c_1 = 0.")
print("     A nonzero c_1 puts in a |x|x term: continuous and C^1, but with a second")
print("     derivative that jumps exactly at the position of the observer.")

print()
print("=" * 78)
print("3) what the conformal (stereographic) projection predicts.  It is the only")
print("   conformal azimuthal map, and it has c_1 = 0")
print("=" * 78)
nu, z = sp.symbols('nu z', positive=True)
r = sp.Symbol('r', positive=True)
b = sp.sqrt(1 - r**2 / nu**2)
A = 2 * nu**2 * (b - 1) + 1
N = 7
lnz = sp.series(sp.integrate(
    sp.series(sp.sqrt(1 - nu**2 * (1 - b)**2) / (b * A), r, 0, N).removeO(), r),
    r, 0, N).removeO()
chi = sp.log(1 + z)
rr = chi
for _ in range(6):
    rr = sp.series(sp.expand(rr - (lnz.subs(r, rr) - chi)), z, 0, 5).removeO()
rr = sp.series(rr, z, 0, 5).removeO()
ga = sp.Symbol("ga", positive=True)                 # the angle gamma', r' = nu sin(gamma')
gam_r = sp.series(sp.asin(r / nu), r, 0, 5).removeO()  # gamma'(r') as a polynomial
for lbl, Fg in [("stereographic   2 nu tan(gamma/2)", 2 * nu * sp.tan(ga / 2)),
                ("f1 of the PRD                    ", nu * ga / (1 - ga / sp.pi))]:
    # D_L = (1+z) D_app,  D_app = D_M F(d)/d,  D_M = r'/sqrt(g00),  d = nu gamma'
    Dg = sp.series(nu * sp.sin(ga) / sp.sqrt(2 * nu**2 * (sp.cos(ga) - 1) + 1) * Fg / (nu * ga),
                   ga, 0, 4).removeO()
    Dr = sp.expand(sp.series(Dg.subs(ga, gam_r), r, 0, 4).removeO())
    dl = sp.series(sp.expand((1 + z) * Dr.subs(r, rr)), z, 0, 4).removeO()
    a2 = sp.simplify(dl.coeff(z, 2) / dl.coeff(z, 1))
    a3 = sp.simplify(dl.coeff(z, 3) / dl.coeff(z, 1))
    q0 = sp.simplify(1 - 2 * a2)
    # d_L = (z/H0)[1 + (1-q0)z/2 - (1 - q0 - 3q0^2 + j0) z^2/6 + ...]
    j0 = sp.simplify(-1 + q0 + 3 * q0**2 - 6 * a3)
    print(f"  {lbl}:  q0 = {sp.nsimplify(q0)},  j0 = {sp.simplify(sp.nsimplify(j0))}")
    d_ = sp.Symbol("d", positive=True)
    Fd = sp.series(Fg.subs(ga, d_ / nu), d_, 0, 4).removeO()   # F as a function of d = nu gamma'
    c1d, c2d = sp.simplify(Fd.coeff(d_, 2)), sp.simplify(Fd.coeff(d_, 3))
    kk = 1/nu**2
    assert sp.simplify(q0 + 2*c1d) == 0
    assert sp.simplify(j0 - (kk - 1 - 2*c1d + 12*c1d**2 - 6*c2d)) == 0
print()
print("  LCDM: q0 = 3 Om/2 - 1,  j0 = 1  for any Om (flat LCDM has j0 = 1).")
print()
print("ALL CHECKS PASSED.")
