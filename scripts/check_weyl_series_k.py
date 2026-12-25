"""C_{trtr} near the observer for general k, by expanding the metric in r' before differentiating.

Cheap because every component is a polynomial from the start.  Order kept: r'^6 in the metric,
which is enough for the first two non-vanishing orders of the Weyl component.
"""
import sympy as sp

t, r, th, ph, k = sp.symbols("t r theta phi k", positive=True)
ORD = 8
b = sp.series(sp.sqrt(1 - k*r**2), r, 0, ORD).removeO()
g00 = sp.expand(1 + 2*(b - 1)/k)
binv = sp.series(1/sp.sqrt(1 - k*r**2), r, 0, ORD).removeO()
binv2 = sp.series(1/(1 - k*r**2), r, 0, ORD).removeO()
X = [t, r, th, ph]
g = sp.Matrix([[g00,            -t*r*binv,     0,          0],
               [-t*r*binv,    -t**2*binv2,   0,          0],
               [0,            0,             -t**2*r**2, 0],
               [0,            0,             0,          -t**2*r**2*sp.sin(th)**2]])
det = sp.expand(g[0,0]*g[1,1] - g[0,1]**2)
gi = sp.zeros(4, 4)
gi[0,0] = sp.series(g[1,1]/det, r, 0, ORD).removeO()
gi[1,1] = sp.series(g[0,0]/det, r, 0, ORD).removeO()
gi[0,1] = gi[1,0] = sp.series(-g[0,1]/det, r, 0, ORD).removeO()
gi[2,2] = -1/(t**2*r**2); gi[3,3] = -1/(t**2*r**2*sp.sin(th)**2)
print("inverse done", flush=True)

def tr(e):
    return sp.expand(sp.series(sp.expand(e), r, 0, ORD).removeO()) if e.has(r) else sp.expand(e)

dg = [[[sp.diff(g[m,n], X[l]) for l in range(4)] for n in range(4)] for m in range(4)]
G = [[[tr(sum(gi[a,l]*(dg[l][m][n] + dg[l][n][m] - dg[m][n][l]) for l in range(4))/2)
       for n in range(4)] for m in range(4)] for a in range(4)]
print("Christoffels done", flush=True)
# R^a_{bcd} = d_c Gamma^a_{db} - d_d Gamma^a_{cb} + Gamma^a_{ce} Gamma^e_{db}
#                                                    - Gamma^a_{de} Gamma^e_{cb} ,
# indexed [a][b][c][d], the convention of check_weyl_component.py.
Rud = [[[[tr(sp.diff(G[a][s][m], X[n]) - sp.diff(G[a][n][m], X[s])
        + sum(G[a][n][l]*G[l][s][m] - G[a][s][l]*G[l][n][m] for l in range(4)))
        for s in range(4)] for n in range(4)] for m in range(4)] for a in range(4)]
Ric = [[tr(sum(Rud[a][m][a][n] for a in range(4))) for n in range(4)] for m in range(4)]
Rs = tr(sum(gi[m,n]*Ric[m][n] for m in range(4) for n in range(4)))
print("Ricci done", flush=True)
# The angular inverse components carry 1/r^2 poles, which the truncation in r handles
# term by term; the scalar at the observer is checked against R(t,0) = -6k/t^2, the exact
# value of check_ricci_base.py.
R_obs = sp.simplify(sp.limit(Rs, r, 0))
print("R(t,0) =", R_obs)
assert sp.simplify(R_obs + 6*k/t**2) == 0

p_, m_, n_, s_ = 0, 1, 0, 1
e = tr(sum(g[p_,a]*Rud[a][m_][n_][s_] for a in range(4)))
e -= sp.Rational(1,2)*(g[p_,n_]*Ric[m_][s_] - g[p_,s_]*Ric[m_][n_]
                       + g[m_,s_]*Ric[p_][n_] - g[m_,n_]*Ric[p_][s_])
e += Rs/6*(g[p_,n_]*g[m_,s_] - g[p_,s_]*g[m_,n_])
C = sp.expand(sp.series(sp.expand(e), r, 0, 6).removeO())
print()
print("=" * 74)
print("C_{trtr} =", sp.collect(sp.simplify(C), r))
print("at r' = 0 :", sp.simplify(C.subs(r, 0)))
# eq:weyl: C_trtr = +(k/3) r'^2 (1 + k r'^2) + O(r'^6), positive near the observer
assert sp.expand(C - k*r**2*(1 + k*r**2)/3) == 0
assert C.subs(r, 0) == 0
for kk in [1, 2, 3]:
    print(f"  k = {kk}: ", sp.simplify(C.subs(k, kk)))
print()
print("ALL CHECKS PASSED.")
