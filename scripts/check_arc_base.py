"""The arc base: the radial identification acting on the comoving arc d, D_app = F(d).

A. The two-jets of the two distances: d has q = 0, j = 2 and D_M has q = 0, j = k - 1, for every k;
   in either base j_base is the sectional curvature at the observer of the comoving space
   d chi^2 + S(chi)^2 dOmega^2 with S the areal radius: S = d(chi) gives K = 2, S = D_M gives K = k - 1.
B. In the arc base the jet lemma, the densities, the radiation-free locus and Omega_Lambda do not depend on k:
   j_app = 2 - 2 c1 + 12 c1^2 - 6 c2, Omega_m = 4 c2 - 8 c1^2, Omega_r = 6 c1^2 - c1 + 1/2 - 3 c2,
   ell = 2 c1^2 - c1/3 + 1/6, Omega_Lambda = 2 c1^2 + c1 - c2 + 1/2.
C. The double root of the power class at k = 1: Omega_r^imp = 0.1713 (w3 = 0) and 0.4213 (w3 = -1/12);
   Omega_r = 0 requires w3 = 1/6 - varpi^2/216 = 0.057101, the artanh scale
   u_star = 6 pi sqrt(2)/sqrt(32 pi^2 - 36 pi - 81) = 2.41611332.
D. The artanh identification at u_star reaches d = 1.0007 for the exponent alpha = pi/27 + 1/6 of the
   double root, 0.9014 for alpha = 1/2 and 0.7306 for alpha = 1, against the edge pi/3.
E. The reference spacetime of the observer, d tau^2 - tau^2 (d chi^2 + S(chi)^2 dOmega^2), has Ricci scalar
   -6k/tau^2 at the observer with S = D_M, which is the scalar of g found in the Lagrangian analysis
   (zero spatial curvature at k = 1), and -18/tau^2 with S = d, the value of g at k = 3, for every k.
"""
import numpy as np
import sympy as sp
from scipy.optimize import brentq

z, c1, c2, k, d, x, K = sp.symbols("z c_1 c_2 k d chi K")
Om, Or = sp.symbols("Omega_m Omega_r")


def jet(D):
    D = sp.expand(sp.series(D, z, 0, 4).removeO())
    b2, b3 = D.coeff(z, 2), D.coeff(z, 3)
    return sp.simplify(-2*b2 - 1), sp.simplify(12*b2**2 + 4*b2 - 6*b3 + 1)


print("A. base two-jets")
dz = z - z**2/2 + z**4/4
DMz = z - z**2/2 + (sp.Rational(1, 2) - k/6)*z**3
qa, ja = jet(dz)
qo, jo = jet(DMz)
print(f"  arc d: q = {qa}, j = {ja};  D_M: q = {qo}, j = {sp.factor(jo)}")
assert qa == 0 and ja == 2 and qo == 0 and sp.simplify(jo - (k - 1)) == 0
L = sp.log(1 + z)
qK, jK = jet(L - K*L**3/6)
assert qK == 0 and sp.simplify(jK - K) == 0
# d(chi) from chi = d + d^3/3 + (1/5 - k/24) d^5
a5 = sp.Symbol("a5")
inv = x - x**3/3 + a5*x**5
chi_of_d = d + d**3/3 + (sp.Rational(1, 5) - k/24)*d**5
a5v = sp.solve(sp.expand(sp.series(chi_of_d.subs(d, inv) - x, x, 0, 6).removeO()).coeff(x, 5), a5)[0]
print(f"  d(chi) = chi - chi^3/3 + ({a5v}) chi^5: sectional curvature 2 at the observer for every k")
S_opt = x + (1 - k)/6*x**3
assert sp.simplify(-6*S_opt.coeff(x, 3) - (k - 1)) == 0

print("B. the arc base is k-independent through second order")
Dapp = sp.series(dz + c1*dz**2 + c2*dz**3, z, 0, 4).removeO()
qapp, japp = jet(Dapp)
assert sp.simplify(qapp + 2*c1) == 0 and sp.expand(japp - (2 - 2*c1 + 12*c1**2 - 6*c2)) == 0
H = sp.expand(sp.series(1/sp.diff(Dapp, z), z, 0, 3).removeO())
assert sp.expand(H - (1 + (1 - 2*c1)*z + (1 - c1 + 4*c1**2 - 3*c2)*z**2)) == 0
Hc = sp.series(sp.sqrt(Om*(1 + z)**3 + Or*(1 + z)**4 + 1 - Om - Or), z, 0, 3).removeO()
dif = sp.expand(H - Hc)
sol = sp.solve([dif.coeff(z, 1), dif.coeff(z, 2)], [Om, Or], dict=True)[0]
assert sp.expand(sol[Om] - (4*c2 - 8*c1**2)) == 0
assert sp.expand(sol[Or] - (6*c1**2 - c1 + sp.Rational(1, 2) - 3*c2)) == 0
assert sp.expand(1 - sol[Om] - sol[Or] - (2*c1**2 + c1 - c2 + sp.Rational(1, 2))) == 0
ell = sp.solve(sol[Or], c2)[0]
assert sp.expand(ell - (2*c1**2 - c1/3 + sp.Rational(1, 6))) == 0
assert sp.simplify(sol[Om].subs(c2, ell) - sp.Rational(2, 3)*(1 - 2*c1)) == 0
print("  j_app, H_app, Omega_m, Omega_r, Omega_Lambda and ell as stated; Omega_m = 2(1-2c1)/3 on the locus")

print("C. double root at k = 1")
gk = sp.pi/3
vp = 2 + 3/gk
Oimp = [sp.N(sp.Rational(1, 2) - 3*w - vp**2/72, 12) for w in (0, sp.Rational(-1, 12))]
print(f"  Omega_r^imp = {float(Oimp[0]):.4f} (w3 = 0), {float(Oimp[1]):.4f} (w3 = -1/12)")
assert round(float(Oimp[0]), 4) == 0.1713 and round(float(Oimp[1]), 4) == 0.4213
w3c = sp.Rational(1, 6) - vp**2/216
ust = 1/sp.sqrt(3*w3c)
assert sp.simplify(ust - 6*sp.pi*sp.sqrt(2)/sp.sqrt(32*sp.pi**2 - 36*sp.pi - 81)) == 0
print(f"  w3 = {float(w3c):.6f}, u_star = {float(sp.N(ust, 15)):.8f}")
assert abs(float(w3c) - 0.057101) < 1e-6 and abs(float(sp.N(ust, 15)) - 2.41611332) < 1e-8
# contact point unchanged: alpha of the double root
alpha = sp.pi/27 + sp.Rational(1, 6)
assert sp.simplify(alpha/gk - (sp.Rational(1, 9) + 1/(2*sp.pi))) == 0

print("D. reach of the artanh identification at k = 1")
GK, U = np.pi/3, float(sp.N(ust, 15))
reach = [brentq(lambda g: g*(1 - g/GK)**(-a) - U, 1e-9, GK - 1e-13) for a in (float(alpha), 0.5, 1.0)]
print("  d_reach =", [round(r, 4) for r in reach], " edge =", round(GK, 4))
assert [round(r, 4) for r in reach] == [1.0007, 0.9014, 0.7306] and all(r < GK for r in reach)

print("E. Ricci scalar of the reference spacetime at the observer")
tau, th, ph = sp.symbols("tau theta phi", positive=True)


def ricci_scalar(S):
    X = [tau, x, th, ph]
    G = sp.diag(1, -tau**2, -tau**2*S**2, -tau**2*S**2*sp.sin(th)**2)
    Gi = G.inv()
    Gam = [[[sum(Gi[a_, e]*(sp.diff(G[e, b], X[c]) + sp.diff(G[e, c], X[b]) - sp.diff(G[b, c], X[e]))
                 for e in range(4))/2 for c in range(4)] for b in range(4)] for a_ in range(4)]
    Ric = sp.zeros(4)
    for b in range(4):
        for c in range(4):
            Ric[b, c] = (sum(sp.diff(Gam[a_][b][c], X[a_]) for a_ in range(4))
                         - sum(sp.diff(Gam[a_][b][a_], X[c]) for a_ in range(4))
                         + sum(Gam[a_][a_][e]*Gam[e][b][c] - Gam[a_][c][e]*Gam[e][b][a_]
                               for a_ in range(4) for e in range(4)))
    return sp.simplify(sum(Gi[a_, b]*Ric[a_, b] for a_ in range(4) for b in range(4)))


R_opt = sp.simplify(sp.limit(ricci_scalar(x + (1 - k)/6*x**3)*tau**2, x, 0))
R_arc = sp.simplify(sp.limit(ricci_scalar(x - x**3/3)*tau**2, x, 0))
print(f"  tau^2 R at the observer: S = D_M gives {R_opt}, S = d gives {R_arc}")
assert sp.simplify(R_opt + 6*k) == 0 and R_arc == -18
print("all checks pass")
