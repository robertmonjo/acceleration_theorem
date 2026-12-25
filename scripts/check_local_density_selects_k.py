# -*- coding: utf-8 -*-
"""Read through Einstein's equations at the observer, the reconstruction carries k times the critical density.

The Einstein tensor of the reconstruction, Eq. (metric), at r' = 0 is that of a perfect fluid with
8 pi G rho = 3 k H^2 and p = -rho/3 for every k (H = 1/t, units of t_0). So k is the local density
parameter rho/rho_c, and the flat Friedmann value rho = rho_c, i.e. a comoving expansion at escape
velocity, is k = 1. Equivalently 2 G m(r)/r = k r^2/t^2, which reaches 1 at the Hubble radius r = t
exactly when k = 1. The metric is expanded in r' to fifth order, enough for the curvature at r' = 0.
"""
import sympy as sp

t, r, th, ph, k = sp.symbols("t r theta phi k", positive=True)
X = [t, r, th, ph]
N = 6
ser = lambda e: sp.expand(sp.series(e, r, 0, N).removeO())

b = ser(sp.sqrt(1 - k*r**2))
g = sp.zeros(4)
g[0, 0] = sp.expand(1 + 2*(b - 1)/k)
g[0, 1] = g[1, 0] = ser(-t*r/sp.sqrt(1 - k*r**2))
g[1, 1] = ser(-t**2/(1 - k*r**2))
g[2, 2] = -t**2*r**2
g[3, 3] = -t**2*r**2*sp.sin(th)**2

gi = sp.zeros(4)
gi[:2, :2] = g[:2, :2].inv().applyfunc(lambda e: ser(sp.cancel(e)))
gi[2, 2], gi[3, 3] = 1/g[2, 2], 1/g[3, 3]
tr = lambda e: ser(e) if sp.sympify(e).has(r) else sp.expand(e)

Gam = [[[tr(sum(gi[a, d]*(sp.diff(g[d, m], X[n]) + sp.diff(g[d, n], X[m]) - sp.diff(g[m, n], X[d]))
                for d in range(4))/2) for n in range(4)] for m in range(4)] for a in range(4)]
def Ric(m, n):
    return sum(sp.diff(Gam[a][m][n], X[a]) - sp.diff(Gam[a][m][a], X[n])
               + sum(Gam[a][a][e]*Gam[e][m][n] - Gam[a][n][e]*Gam[e][m][a] for e in range(4))
               for a in range(4))
Rmix = gi*sp.Matrix(4, 4, lambda m, n: Ric(m, n))
at0 = lambda e: sp.simplify(sp.limit(sp.expand(e), r, 0))
R0 = at0(sum(Rmix[i, i] for i in range(4)))
G = [at0(Rmix[i, i]) - R0/2 for i in range(4)]
H = 1/t

print("R(t,0)                 =", R0)
print("G^0_0(t,0)             =", sp.simplify(G[0]))
print("G^r_r = G^th_th(t,0)   =", sp.simplify(G[1]), "=", sp.simplify(G[2]))
assert sp.simplify(R0 + 6*k*H**2) == 0
assert sp.simplify(G[0] - 3*k*H**2) == 0
w = sp.simplify(-G[1]/G[0])
assert w == sp.Rational(-1, 3) and sp.simplify(G[1] - G[2]) == 0 and sp.simplify(G[1] - G[3]) == 0
print("perfect fluid at the observer: 8 pi G rho = 3 k H^2, w = p/rho =", w)
print("density parameter rho/rho_c = k ; flat Friedmann 8 pi G rho = 3 H^2  <=>  k = 1")

rr = sp.Symbol("rr", positive=True)
ratio = sp.Rational(8, 3)*sp.pi*(3*k*H**2/(8*sp.pi))*rr**2   # 2 G m/r with m = 4 pi rho r^3/3, G = 1
print("2 G m(r)/r =", sp.simplify(ratio), "; at the Hubble radius r = t:", sp.simplify(ratio.subs(rr, t)))
assert sp.simplify(ratio.subs(rr, t) - k) == 0
print("\nALL CHECKS PASSED.")
