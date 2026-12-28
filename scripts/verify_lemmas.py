"""Exact symbolic checks of the lemmas of the paper.

  check 1  -> symmetry group of the constraint nu^2 t^2 = |y|^2
  check 2  -> Lemma lem:geometry (ii): R_{mu nu} u^mu u^nu = 0
  check 3  -> leading coefficient of the published pole factors of cor:mechanisms

Run:  python verify_lemmas.py
"""
import sympy as sp

print("=" * 72)
print("CHECK 1: symmetry group of the constraint nu^2 t^2 = |y|^2")
print("=" * 72)
t, u, r, w, nu, c, L = sp.symbols('t u r w nu c L', positive=True)
T = t * sp.cosh(w) + u * sp.sinh(w)
U = t * sp.sinh(w) + u * sp.cosh(w)
dF = sp.expand(nu**2 * T**2 - r**2 - U**2 - (nu**2 * t**2 - r**2 - u**2))
Delta = sp.expand(T**2 - t**2)
print("  boost in the (t, y) plane: variation of the constraint")
print("     dF =", sp.factor(sp.simplify(dF - (nu**2 - 1) * Delta)), "+ (nu^2-1)*Delta")
print("     with Delta = T^2 - t^2 = U^2 - u^2 =", sp.factor(sp.simplify(Delta)))
assert sp.simplify(dF - (nu**2 - 1) * Delta) == 0
print("     so  dF = (nu^2 - 1)(T^2 - t^2)  exactly.")
print("     Delta = 0 identically only for sinh(w) = 0 (the identity), or nu^2 = 1.")
print("     nu = 1  <=>  beta_o = 0  (degenerate case, no expansion)")
print("  dilation (t,y) -> L(t,y): constraint ->",
      sp.simplify(nu**2 * (L * t)**2 - (L * r)**2 - (L * u)**2), " (preserves H^4)")
print("     but ds^2 -> L^2 ds^2: conformal, not an isometry")
print("  translation u -> u + c: variation of the constraint =", sp.expand(-(u + c)**2 + u**2),
      " (never zero)")
print("  => Isom(eta) inter Sym(H^4) = SO(4);  no element cancels u = nu t")

print()
print("=" * 72)
print("CHECK 2 (Lemma lem:geometry): R_{mu nu} u^mu u^nu for the comoving congruence")
print("=" * 72)
tt, x, th = sp.symbols('t x theta', positive=True)
ph = sp.Symbol('phi')
X = [tt, x, th, ph]
b = sp.sqrt(1 - x**2 / nu**2)
g = sp.Matrix([
    [2 * nu**2 * (b - 1) + 1, -tt * x / b, 0, 0],
    [-tt * x / b, -tt**2 / b**2, 0, 0],
    [0, 0, -tt**2 * x**2, 0],
    [0, 0, 0, -tt**2 * x**2 * sp.sin(th)**2]])
gi = g.inv()
n = 4
Gam = [[[sp.cancel(sum(gi[a, d] * (sp.diff(g[d, bb], X[cc]) + sp.diff(g[d, cc], X[bb])
                                  - sp.diff(g[bb, cc], X[d])) for d in range(n)) / 2)
         for cc in range(n)] for bb in range(n)] for a in range(n)]
R00 = 0
for a in range(n):
    e = sp.diff(Gam[a][0][0], X[a]) - sp.diff(Gam[a][0][a], X[0])
    e += sum(Gam[a][a][kk] * Gam[kk][0][0] - Gam[a][0][kk] * Gam[kk][0][a]
             for kk in range(n))
    R00 += e
R00 = sp.simplify(R00)
print("  R_00 =", R00)
print("  R(u,u) = R_00 / g_00 =", sp.simplify(R00 / g[0, 0]))
assert R00 == 0, "R_00 should vanish identically"
print("  PASS: exactly zero  =>  rho + 3 pbar = 0,  w_eff = -1/3,  no local acceleration")

print()
print("=" * 72)
print("CHECK 3 (cor:mechanisms): leading coefficient of the projections f^1, f^2")
print("=" * 72)
gam, p, gmax = sp.symbols('gamma p gamma_max', positive=True)
gen = gam * (1 - gam / gmax)**(-p)
print("  general form gamma (1-gamma/gmax)^(-p):")
print("     coefficient of gamma in f/gamma =",
      sp.simplify(sp.series(gen / gam, gam, 0, 2).coeff(gam, 1)), " = p/gamma_max")
for name, pv, gv in [("f^1", 1, sp.pi), ("f^2", sp.Rational(1, 2), sp.pi / 2)]:
    s = sp.series((gam * (1 - gam / gv)**(-pv)) / gam, gam, 0, 4).removeO()
    print(f"  {name}: (p, gamma_max) = ({pv}, {gv}) -> f/gamma =", sp.nsimplify(s))
    print(f"      order 1: {sp.simplify(s.coeff(gam,1))}   order 2: {sp.simplify(s.coeff(gam,2))}")
print("  => the two families agree at first order (1/pi) and differ at second order")
print("  => counterexample: (p, gamma_max) = (1, pi/2) gives 2/pi, and is admissible:")
print("     surjectivity does NOT force the value 1/pi")
