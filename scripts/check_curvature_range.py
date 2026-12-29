# -*- coding: utf-8 -*-
"""The range of the curvature parameter k: Eq. eq:gammak of the paper and Section S3 of the supplementary material.

With c = cos gamma', g_00 = 1 + 2 (c - 1)/k. The edge g_00 = 0 is the sphere c = 1 - k/2.

  (a) its areal radius is r' = sqrt(1 - k/4), positive for k < 4 and zero at k = 4, where it is the antipode, a point;
  (b) at k = 2 it lies on the equator gamma' = pi/2;
  (c) for k <= 4 the redshift diverges at the edge; for k > 4, g_00 >= 1 - 4/k > 0 and the redshift of the antipode is
      finite;
  (d) for k > 2 the equator lies inside the chart, at a finite redshift, and there the projection from the centre has
      its pole;
  (e) for k < 4 the metric is regular on the edge: the (t, gamma') block has determinant -(4 - k) t^2/(4 k t_0^2) and
      the Ricci scalar is -8k/((4 - k) t^2). At k = 4 the determinant vanishes and the scalar diverges as
      -32/(t^2 (pi - gamma')^2), so the range is 1 <= k < 4.
"""
import numpy as np
import sympy as sp
from scipy.integrate import quad

k, c = sp.symbols("k c", positive=True)
g00 = 1 + 2*(c - 1)/k
edge = sp.solve(g00, c)[0]
assert sp.simplify(edge - (1 - k/2)) == 0
r2 = sp.simplify((1 - edge**2)/k)
assert sp.simplify(r2 - (1 - k/4)) == 0 and r2.subs(k, 4) == 0 and edge.subs(k, 4) == -1
print("(a) areal radius of the edge: r'^2 =", sp.expand(r2), "; k = 4: antipode, radius 0")
assert edge.subs(k, 2) == 0
print("(b) k = 2: the edge is the equator, cos gamma_k = 0")
assert sp.simplify(g00.subs(c, -1) - (1 - 4/k)) == 0


def log1pz(kk, angle):
    """log(1+z) along the past light cone up to the angle, Eq. eq:xi of the supplementary material in the angle."""
    def f(x):
        return np.sqrt(max(1 - (1 - np.cos(x))**2/kk, 0.0))/np.sqrt(kk)/(1 + 2*(np.cos(x) - 1)/kk)
    return quad(f, 0, angle, limit=400)[0]


for kk in (1.0, 1.5, 2.0, 3.0, 3.9, 4.0):
    gk = np.arccos(1 - kk/2)
    step = log1pz(kk, gk*(1 - 1e-6)) - log1pz(kk, gk*(1 - 1e-4))
    # near the edge log(1+z) = -A log(1 - gamma'/gamma_k) + const, with A = 1/2 for k < 4 and A = sqrt(2) at k = 4
    A = np.sqrt(2) if kk == 4.0 else 0.5
    assert abs(step/(A*np.log(100)) - 1) < 2e-3, (kk, step)
print("(c) k <= 4: log(1+z) = -A log(1 - gamma'/gamma_k) + const at the edge, A = 1/2 (k < 4), sqrt(2) (k = 4)")
for kk in (4.5, 5.0, 8.0):
    z1 = np.exp(log1pz(kk, np.pi))
    assert np.isfinite(z1) and z1 < 20
    print(f"    k = {kk}: 1+z = {z1:.2f} at the antipode")
assert round(np.exp(log1pz(5.0, np.pi)), 2) == 9.05
for kk in (2.5, 3.0, 4.0):
    assert 1 - 2/kk > 0 and np.isfinite(log1pz(kk, np.pi/2))
    print(f"(d) k = {kk}: 1+z = {np.exp(log1pz(kk, np.pi/2)):.2f} at the equator, inside the chart")

t, x, th, ph, e = sp.symbols("t x theta phi epsilon", positive=True)
X, N4 = (t, x, th, ph), range(4)
g = sp.zeros(4)                                    # Eq. eq:metricangle with t_0 = 1
g[0, 0] = 1 + 2*(sp.cos(x) - 1)/k
g[0, 1] = g[1, 0] = -t*sp.sin(x)/k
g[1, 1] = -t**2/k
g[2, 2] = -t**2*sp.sin(x)**2/k
g[3, 3] = g[2, 2]*sp.sin(th)**2
gi = g.inv().applyfunc(sp.simplify)
G = [[[sum(gi[a, d]*(sp.diff(g[d, b], X[m]) + sp.diff(g[d, m], X[b]) - sp.diff(g[b, m], X[d])) for d in N4)/2
       for m in N4] for b in N4] for a in N4]


def ricci(b, n):
    return sum(sp.diff(G[a][b][n], X[a]) - sp.diff(G[a][b][a], X[n])
               + sum(G[a][a][m]*G[m][b][n] - G[a][n][m]*G[m][b][a] for m in N4) for a in N4)


R = sp.simplify(sum(gi[a, b]*ricci(a, b) for a in N4 for b in N4 if gi[a, b] != 0))
assert sp.simplify(sp.limit(R, x, 0) + 6*k/t**2) == 0          # the value at the observer, appendix app:ricci
Rc = sp.simplify(sp.expand_trig(R).subs(sp.sin(x), sp.sqrt(1 - c**2)).subs(sp.cos(x), c))
assert sp.simplify(Rc.subs(c, edge) + 8*k/((4 - k)*t**2)) == 0
det = sp.simplify(g[0, 0]*g[1, 1] - g[0, 1]**2)
assert sp.simplify(sp.expand(det).subs(sp.sin(x)**2, 1 - sp.cos(x)**2).subs(sp.cos(x), edge) + (4 - k)*t**2/(4*k)) == 0
assert sp.limit(sp.simplify(R.subs(k, 4)*t**2).subs(x, sp.pi - e)*e**2, e, 0) == -32
assert sp.simplify(det.subs(k, 4).subs(x, sp.pi)) == 0
print("(e) on the edge: det (t, gamma') = -(4 - k) t^2/(4k), Ricci scalar -8k/((4 - k) t^2); both degenerate at k = 4")
print("ALL CHECKS PASSED")
