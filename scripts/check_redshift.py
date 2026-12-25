"""Derivation of the redshift in chart D, without assuming the Friedmann relation.

xi = t d_t is a HOMOTHETY of g (Lie_xi g = 2g). For a homothety,
   d/dlambda [ g(k,xi) ] = k^mu k^nu grad_mu xi_nu = k^mu k^nu g_mu_nu = 0
along NULL geodesics. So  C := g(k, t d_t)  is conserved, and

   g(k,u) = C / (t sqrt(A)),      u = d_t/sqrt(A),  A := g_00

whence   1 + z = (t_o sqrt(A_o)) / (t_e sqrt(A_e))   with A_o = A(0) = 1.

This fixes q_base with no prescription. Units t_o = 1.
"""
import sympy as sp

t, r, th, nu, z = sp.symbols('t r theta nu z', positive=True)
ph = sp.Symbol('phi')
X = [t, r, th, ph]
b = sp.sqrt(1 - r**2 / nu**2)
A = 2 * nu**2 * (b - 1) + 1
g = sp.Matrix([[A, -t * r / b, 0, 0],
               [-t * r / b, -t**2 / b**2, 0, 0],
               [0, 0, -t**2 * r**2, 0],
               [0, 0, 0, -t**2 * r**2 * sp.sin(th)**2]])

print("=" * 74)
print("1) xi = t d_t is a homothety:  Lie_xi g = 2 g ?")
print("=" * 74)
xi = [t, 0, 0, 0]
Lie = sp.zeros(4, 4)
for m in range(4):
    for n in range(4):
        e = sum(xi[l] * sp.diff(g[m, n], X[l]) for l in range(4))
        e += sum(g[l, n] * sp.diff(xi[l], X[m]) for l in range(4))
        e += sum(g[m, l] * sp.diff(xi[l], X[n]) for l in range(4))
        Lie[m, n] = sp.simplify(e)
diff = sp.simplify(Lie - 2 * g)
print("   Lie_xi g - 2g =", diff.tolist())
assert diff == sp.zeros(4, 4)
print("   PASS. So C = g(k, t d_t) is conserved along null geodesics.")

print()
print("=" * 74)
print("2) derived redshift relation")
print("=" * 74)
print("   1 + z = t_o sqrt(A(0)) / (t_e sqrt(A(r_e))),   A(0) =", sp.simplify(A.subs(r, 0)))
print("   => ln(1+z) = ln(t_o/t_e) - (1/2) ln A(r_e)")
print("   The Friedmann relation 1+z = t_o/t_e holds only if A == 1, that is at r = 0.")

# ingoing null geodesic:  -dt/t = F dr
y = sp.Symbol('y')
roots = sp.solve(sp.Eq(A + 2 * (-t * r / b) * y + (-t**2 / b**2) * y**2, 0), y)
inc = [R for R in roots
       if sp.N(R.subs({r: sp.Rational(1, 10), nu: sp.Rational(4, 5), t: 1})) < 0][0]
F = sp.simplify(-1 / (t * inc))
N = 7
xiF = sp.integrate(sp.series(F, r, 0, N).removeO(), r)          # = ln(t_o/t_e)
lnz = sp.series(xiF - sp.log(A) / 2, r, 0, N).removeO()          # = ln(1+z)
print()
print("   ln(t_o/t_e) =", sp.simplify(sp.series(xiF, r, 0, 4).removeO()))
print("   -(1/2)lnA   =", sp.simplify(sp.series(-sp.log(A) / 2, r, 0, 4).removeO()))
print("   ln(1+z)     =", sp.simplify(sp.series(lnz, r, 0, 5).removeO()))
c2 = sp.simplify(sp.series(lnz, r, 0, 3).removeO().coeff(r, 2))
print("   coefficient of r^2 in ln(1+z):", c2, "  <- the shift term and the lapse cancel")
assert c2 == 0
print("   PASS: no r^2 term, as in eq. (395) of the PRD, now derived.")

print()
print("=" * 74)
print("3) q_base from the derived relation and Etherington d_L = (1+z)^2 d_A")
print("=" * 74)
print("   d_A = a_e r' = (t_e/t_o) r',   t_o/t_e = (1+z) sqrt(A)")
print("   => d_L = (1+z)^2 (t_e/t_o) r' = (1+z) r' / sqrt(A)")
chi = sp.log(1 + z)
rr = chi
for _ in range(5):                                    # invert ln(1+z) = lnz(r)
    rr = sp.series(sp.expand(rr - (lnz.subs(r, rr) - chi)), z, 0, 5).removeO()
rr = sp.series(rr, z, 0, 4).removeO()
print("   r'(z) =", sp.simplify(sp.nsimplify(rr)))
for lbl, dl in [("d_L = (1+z) r'            (PRD formula)", (1 + z) * r),
                ("d_L = (1+z) r'/sqrt(A)    (Etherington)", (1 + z) * r / sp.sqrt(A))]:
    ex = sp.series(sp.expand(dl.subs(r, rr)), z, 0, 3).removeO()
    Acoef = sp.simplify(ex.coeff(z, 2))
    print(f"   {lbl}:  A2 = {Acoef},  q_base = {sp.simplify(1 - 2 * Acoef)}")

dl_etherington = sp.series(
    sp.expand(((1 + z) * r / sp.sqrt(A)).subs(r, rr)), z, 0, 3
).removeO()
A2_etherington = sp.simplify(dl_etherington.coeff(z, 2))
q_base_etherington = sp.simplify(1 - 2 * A2_etherington)
assert A2_etherington == sp.Rational(1, 2)
assert q_base_etherington == 0
print("   PASS assertions: A2 = 1/2, q_base = 0")

print()
print("=" * 74)
print("4) with general projection:  d_L = (1+z) F(r')/sqrt(A)")
print("=" * 74)
p, gmax = sp.symbols('p gamma_max', positive=True)
gam = sp.asin(r / nu)
proj = nu * gam * (1 - gam / gmax) ** (-p)
for lbl, dl in [("without sqrt(A)", (1 + z) * proj),
                ("with sqrt(A)   ", (1 + z) * proj / sp.sqrt(A))]:
    ex = sp.series(sp.expand(dl.subs(r, rr)), z, 0, 3).removeO()
    q = sp.simplify(1 - 2 * ex.coeff(z, 2))
    print(f"   {lbl}: q_app =", sp.simplify(q))

print()
print("=" * 74)
print("5) comparison with the integrand of eq. (395) of the PRD")
print("=" * 74)
xi_paper = sp.sqrt(1 - nu**2 * (1 - b)**2) / (b * A)
xip = sp.integrate(sp.series(xi_paper, r, 0, N).removeO(), r)
d = sp.simplify(sp.series(xip - lnz, r, 0, 6).removeO())
print("   int(395) - ln(1+z)_derived =", sp.simplify(sp.expand(d)))
print("   order r^2:", sp.expand(d).coeff(r, 2), "  r^3:", sp.expand(d).coeff(r, 3),
      "  r^4:", sp.simplify(sp.expand(d).coeff(r, 4)))
print()
print("   => zero. And not only as a series: it is an exact IDENTITY.")
print()
print("   Proof: integrand(395) = F + r/(bA), and  -dA/dr = 2r/b  exactly, so")
print("   d/dr[-(1/2) ln A] = -A'/(2A) = r/(bA).  Integrating from r=0 with A(0)=1:")
print("      int integrand(395) dr = ln(t_o/t_e) - (1/2) ln A = ln(1+z).")
print("   Eq. (395) of the PRD is NOT a prescription: it is the correct redshift relation.")
print("   The shift term it seemed to 'lack' is exactly the gravitational factor sqrt(A).")
print("   Check of the identity -A' = 2r/b:",
      sp.simplify(-sp.diff(A, r) - 2 * r / b))
assert sp.simplify(-sp.diff(A, r) - 2 * r / b) == 0
print("   PASS")
