"""Independent rederivation: why H^4 and not something else.

The natural class is the QUADRICS of R^{1,4} that are homogeneous and isotropic about the
origin,
   nu^2 t^2 - |y|^2 = alpha ,   y in R^4,  alpha in R
This is not a surface of revolution built by hand: it is a level set of the ambient
interval. alpha = 0 gives the cone; alpha != 0 gives the hyperboloids (de Sitter and
company), as Monjo (2017) already notes.

The question: which of them has a FINITE-TIME ORIGIN with Lorentzian signature?
"""
import sympy as sp

t, nu, al = sp.symbols('t nu alpha', positive=True)
be2 = 1 - nu**2                                   # beta_o^2

def induced(alpha_val, label):
    R = sp.sqrt(nu**2*t**2 - alpha_val)           # radius of the S^3 section
    Rd = sp.diff(R, t)
    lapse = sp.simplify(1 - Rd**2)                # coefficient of dt^2
    print(f"  {label}")
    print(f"     R(t)        = {sp.simplify(R)}")
    print(f"     1 - R'^2    = {sp.simplify(lapse)}")
    return R, lapse

print("=" * 78)
print("1) induced metric:  h = (1 - R'^2) dt^2 - R^2 dOmega_3^2")
print("=" * 78)
R0, L0 = induced(0, "alpha = 0  (cone)")
print(f"     -> lapse CONSTANT = {sp.simplify(L0)} = beta_o^2 > 0, and R -> 0 as t -> 0")
assert sp.simplify(L0 - be2) == 0 and sp.diff(L0, t) == 0       # constant lapse beta_o^2
assert sp.simplify(R0 - nu*t) == 0 and sp.limit(R0, t, 0) == 0    # an origin at finite time
print()
Ra, La = induced(al, "alpha > 0  (hyperboloid)")

print()
print("=" * 78)
print("2) where it is Lorentzian, and what the minimum radius is")
print("=" * 78)
cond = sp.solve(sp.Eq(La, 0), t)
print("  alpha > 0: the signature is Lorentzian only if 1 - R'^2 > 0, that is t >", cond)
t_min = sp.sqrt(al)/(nu*sp.sqrt(be2))
R_at = sp.simplify(sp.sqrt(nu**2*t_min**2 - al))
print("  radius at the threshold:  R =", sp.simplify(sp.radsimp(R_at)))
print("  simplified             :  R =", sp.simplify(sp.sqrt(al)*nu/sp.sqrt(be2)))
print("  check                  :", sp.simplify(R_at - sp.sqrt(al)*nu/sp.sqrt(be2)))
num = {nu: sp.Rational(7, 10), al: sp.Rational(3, 10)}               # 0 < nu < 1, alpha > 0
assert abs(float(sp.N((R_at - sp.sqrt(al)*nu/sp.sqrt(be2)).subs(num)))) < 1e-12
assert abs(float(sp.N(La.subs(t, t_min).subs(num)))) < 1e-12      # lapse vanishes at t_min
assert float(sp.N(La.subs(t, (sp.sqrt(al)/nu + t_min)/2).subs(num))) < 0   # not Lorentzian before it
assert float(sp.N(La.subs(t, 2*t_min).subs(num))) > 0              # Lorentzian after it
assert float(sp.N(R_at.subs(num))) > 0                              # positive minimum radius
# alpha < 0: R^2 = nu^2 t^2 + |alpha| has a positive minimum at t = 0
am = sp.Symbol("a_minus", positive=True)
assert sp.minimum(nu**2*t**2 + am, t, sp.Interval(0, sp.oo)) == am
print()
print("  => with alpha > 0 the scale factor has a POSITIVE MINIMUM R_min = sqrt(alpha) nu/beta_o.")
print("     There is no origin: there is a bounce. And with alpha < 0, R^2 = nu^2 t^2 + |alpha| >= |alpha|,")
print("     again a positive minimum.")
print()
print("=" * 78)
print("3) what the selection gives")
print("=" * 78)
print("  Only alpha = 0 meets both conditions at once:")
print("    (i)  R -> 0 at finite time  (an origin, the Big Bang condition)")
print("    (ii) a constant positive lapse throughout  (Lorentzian all the way to the origin)")
print("  So a finite initial time selects alpha = 0 among the quadrics, and the cone is")
print("  unique up to the constant beta_o.")
print()
print("  Equivalently: alpha = 0 is the only quadric invariant under the ambient dilation")
print("  (T,y) -> lambda (T,y), which is the symmetry behind the homothety L_{t d_t} g = 2 g.")
lam_, Y = sp.symbols("lambda Y", positive=True)
alpha_r = sp.Symbol("alpha_r", real=True)
# the level set nu^2 T^2 - Y^2 = alpha is mapped to the level set lambda^2 alpha;
# invariance for some lambda != 1 forces alpha = 0
assert sp.solve(sp.Eq(lam_**2*alpha_r, alpha_r).subs(lam_, 2), alpha_r) == [0]
print()
print("ALL CHECKS PASSED.")
