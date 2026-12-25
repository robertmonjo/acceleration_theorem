# -*- coding: utf-8 -*-
"""The base distance taken as the optical one, D_M = D_L/(1+z) = r'/sqrt(g00), instead of the arc d.

The arc base is the main one of the manuscripts (check_arc_base.py, check_arc_inverse.py); this script
checks the optical base, which they give as the alternative.

A. D_M = d + a d^3 + O(d^5), a = 1/2 - k/6: the base two-jet is q = 0, j = k - 1.
B. A map F applied to D_M has the same quadratic coefficient c_1 whether it is written in d or in D_M,
   since the two variables differ at third order: the sign q_app = -2 c_1 < 0 is unchanged.
C. With F acting on D_M, the radiation-free locus and the tangency for the class
   f = c1^2/2 + sqrt(k) rho c1/(2 gamma_k) + k w3: the contact point c_1^* is unchanged; only the
   envelope coefficient w3 that the double root requires moves. Values at k = 1, rho = 1.
"""
import sympy as sp
d, k, z, c1, c2, w3, rho = sp.symbols("d k z c1 c2 w3 rho", real=True)
r = sp.sin(sp.sqrt(k)*d)/sp.sqrt(k); A = 1 + 2*(sp.cos(sp.sqrt(k)*d) - 1)/k
DM = sp.series(r/sp.sqrt(A), d, 0, 5).removeO()
a = sp.expand(DM.coeff(d, 3)); print("A. D_M = d + a d^3, a =", a); assert sp.simplify(a - (sp.Rational(1,2) - k/6)) == 0
dz = z - z**2/2 + 0*z**3
DMz = sp.expand(sp.series(DM.subs(d, dz), z, 0, 4).removeO())
q = -2*DMz.coeff(z, 2) - 1; j = 12*DMz.coeff(z,2)**2 + 4*DMz.coeff(z,2) - 6*DMz.coeff(z,3) + 1
print("   optical base: q =", sp.simplify(q), ", j =", sp.simplify(j)); assert q == 0 and sp.simplify(j - (k - 1)) == 0

# B: G(D) = F(d(D)), d(D) = D - a D^3 + ...
D = sp.Symbol("D")
G = sp.expand(sp.series((D - a*D**3) + c1*(D - a*D**3)**2 + c2*(D - a*D**3)**3, D, 0, 4).removeO())
print("B. F in the D_M variable: c1' =", G.coeff(D, 2), ", c2' =", sp.simplify(G.coeff(D, 3)))
assert G.coeff(D, 2) == c1

# C: Omega_r = (j_app - 1)/2 for a flat comparator with matter, radiation and Lambda
def Omr(jbase):
    japp = jbase - 2*c1 + 12*c1**2 - 6*c2
    return sp.expand((japp - 1)/2)
gk = sp.acos(1 - k/2)
f = c1**2/2 + sp.sqrt(k)*rho*c1/(2*gk) + k*w3
for name, jb in (("arc base     j_base = 2  ", 2), ("optical base j_base = k-1", k - 1)):
    P = sp.expand(Omr(jb).subs(c2, f))          # attributed radiation along the class
    cstar = sp.solve(sp.diff(P, c1), c1)[0]
    w3s = sp.solve(P.subs(c1, cstar), w3)[0]
    cs1 = sp.nsimplify(cstar.subs({k: 1, rho: 1})); w1 = w3s.subs({k: 1, rho: 1})
    print(f"C. {name}: c1* = {sp.simplify(cstar)} ; at k=1, rho=1: c1* = {float(cs1):.9f},"
          f" q_app = {float(-2*cs1):.9f}, w3 = {float(w1):.9f}")
    assert abs(float(cs1) - 0.270266054) < 1e-9 and abs(float(-2*cs1) + 0.540532108) < 1e-9
    assert sp.simplify(cstar - (sp.Rational(1, 9) + sp.sqrt(k)*rho/(6*gk))) == 0
    if name.startswith("arc"):
        assert abs(float(w1) - 0.0571010566) < 1e-9
    if name.startswith("optical"):
        assert abs(float(w1) + 0.2762322767) < 1e-9
        assert sp.simplify(k*w3s - ((k - 2)/6 - (2 + 3*sp.sqrt(k)*rho/gk)**2/216)) == 0
        u0 = 1/sp.sqrt(-3*w1); print(f"   w3 < 0: real arctan envelope u0 arctan(u/u0) with u0 = {float(u0):.9f}")
        assert abs(float(u0) - 1.0985053) < 1e-7
print("\nALL CHECKS PASSED.")
