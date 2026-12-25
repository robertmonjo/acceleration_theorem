"""q_0 and j_0 for a general ODD radial projection.

F(gamma) = gamma + c2 gamma^3 + c3 gamma^5 + ...   (imparella <=> mapa C^inf a l'observador)
r' = nu sin(gamma)  (comoving transverse radius of the spherical section)
f_hat_r = nu F(gamma),  d_L = (1+z) f_hat_r / sqrt(A)   (Cor. 19)

Casos: estereografica c2=1/12, gnomonica c2=1/3, equidistant c2=0, equiarea c2=-1/24,
with c2 free, to see where it enters.
"""
import sympy as sp

nu, z, r = sp.symbols('nu z r', positive=True)
c2, c3 = sp.symbols('c2 c3', real=True)
b = sp.sqrt(1 - r**2 / nu**2)
A = 2 * nu**2 * (b - 1) + 1
N = 8

# ln(1+z) exacte (Prop. 18) -> r'(z)
lnz = sp.series(sp.integrate(
    sp.series(sp.sqrt(1 - nu**2 * (1 - b)**2) / (b * A), r, 0, N).removeO(), r),
    r, 0, N).removeO()
chi = sp.log(1 + z)
rr = chi
for _ in range(7):
    rr = sp.series(sp.expand(rr - (lnz.subs(r, rr) - chi)), z, 0, 6).removeO()
rr = sp.series(rr, z, 0, 5).removeO()

gam = sp.asin(r / nu)


def cosmography(F, label):
    dl = sp.series(sp.expand(((1 + z) * nu * F / sp.sqrt(A)).subs(r, rr)), z, 0, 4).removeO()
    a1 = sp.simplify(dl.coeff(z, 1))
    a2 = sp.simplify(dl.coeff(z, 2) / a1)
    a3 = sp.simplify(dl.coeff(z, 3) / a1)
    q0 = sp.simplify(1 - 2 * a2)
    j0 = sp.simplify(1 - q0 - 3 * q0**2 - 6 * a3)
    print(f"  {label:<34} q_0 = {sp.nsimplify(q0)!s:<12} j_0 = {sp.simplify(sp.nsimplify(j0))}")
    return q0, j0


print("=" * 78)
print("familia imparella general  F = gamma + c2 gamma^3 + c3 gamma^5")
print("=" * 78)
q, j = cosmography(gam + c2 * gam**3 + c3 * gam**5, "F imparella general")
print()
print("  q_0 depen de c2 o c3?  dq/dc2 =", sp.diff(q, c2), "   dq/dc3 =", sp.diff(q, c3))
assert sp.diff(q, c2) == 0 and sp.diff(q, c3) == 0
print("  => q_0 does NOT depend on the choice within the odd class. PASS")
print("  j_0 does depend on it:  dj/dc2 =", sp.simplify(sp.diff(j, c2)),
      "   dj/dc3 =", sp.simplify(sp.diff(j, c3)))

print()
print("=" * 78)
print("casos concrets")
print("=" * 78)
for lbl, F in [("equidistant   F = gamma", gam),
               ("estereografica 2tan(g/2)", 2 * sp.tan(gam / 2)),
               ("gnomonica      tan(g)", sp.tan(gam)),
               ("equiarea      2sin(g/2)", 2 * sp.sin(gam / 2))]:
    cosmography(F, lbl)
print()
print("=" * 78)
print("and what happens if the SMALLEST even term is added: F = gamma + eps gamma^2")
print("=" * 78)
eps = sp.Symbol('epsilon', real=True)
qe, je = cosmography(gam + eps * gam**2, "F = gamma + eps gamma^2")
print("  dq_0/d eps =", sp.simplify(sp.diff(qe, eps)), "  <- the even term is the only one that moves q_0")
