"""The Weyl tensor of the reconstruction is not identically zero: a closed statement.

For a spherically symmetric metric the Weyl tensor has a single independent component, so one
non-vanishing component with all indices down settles it.  No index is raised, which keeps the
computation cheap.
"""
import sympy as sp

t, r, th, ph = sp.symbols("t r theta phi", positive=True)
k = sp.Integer(1)   # the endpoint; general k is not needed for a non-vanishing statement
b = sp.sqrt(1 - k*r**2)
g00 = 1 + 2*(b - 1)/k
X = [t, r, th, ph]
g = sp.Matrix([[g00,      -t*r/b,     0,          0],
               [-t*r/b, -t**2/b**2, 0,          0],
               [0,      0,          -t**2*r**2, 0],
               [0,      0,          0,          -t**2*r**2*sp.sin(th)**2]])
gi = g.inv().applyfunc(sp.cancel)
dg = [[[sp.diff(g[m, n], X[l]) for l in range(4)] for n in range(4)] for m in range(4)]
G = [[[sp.cancel(sum(gi[a, l]*(dg[l][m][n] + dg[l][n][m] - dg[m][n][l]) for l in range(4))/2)
       for n in range(4)] for m in range(4)] for a in range(4)]
print("Christoffels done", flush=True)
# R^a_{bcd} = d_c Gamma^a_{db} - d_d Gamma^a_{cb} + Gamma^a_{ce} Gamma^e_{db}
#                                                    - Gamma^a_{de} Gamma^e_{cb} ,
# indexed [a][b][c][d].  The earlier version of this line carried the last three indices
# in the order (c, d, b), which is the same tensor relabelled but makes the contraction
# below return -Ric_{bd}, and so negated the Weyl tensor.
Rud = [[[[sp.cancel(sp.diff(G[a][s][m], X[n]) - sp.diff(G[a][n][m], X[s])
        + sum(G[a][n][l]*G[l][s][m] - G[a][s][l]*G[l][n][m] for l in range(4)))
        for s in range(4)] for n in range(4)] for m in range(4)] for a in range(4)]
Ric = [[sp.cancel(sum(Rud[a][m][a][n] for a in range(4))) for n in range(4)] for m in range(4)]
Rs = sp.cancel(sum(gi[m, n]*Ric[m][n] for m in range(4) for n in range(4)))
print("Ricci done", flush=True)

def Rdown(p, m, n, s):
    return sp.cancel(sum(g[p, a]*Rud[a][m][n][s] for a in range(4)))

def Weyl(p, m, n, s):
    e = Rdown(p, m, n, s)
    e -= sp.Rational(1, 2)*(g[p, n]*Ric[m][s] - g[p, s]*Ric[m][n]
                            + g[m, s]*Ric[p][n] - g[m, n]*Ric[p][s])
    e += Rs/6*(g[p, n]*g[m, s] - g[p, s]*g[m, n])
    return sp.cancel(sp.together(e))

for name, idx in [("C_{theta phi theta phi}", (2, 3, 2, 3)), ("C_{t r t r}", (0, 1, 0, 1))]:
    C = Weyl(*idx)
    print()
    print("=" * 78)
    print(f"  {name} = {sp.nsimplify(sp.radsimp(sp.cancel(C)))}")
    print(f"  at r' = 0 : {sp.simplify(C.subs(r, 0))}")
    ser = sp.series(C, r, 0, 5).removeO()
    print(f"  series about the observer : {sp.expand(ser)}")
    print(f"  identically zero? {sp.cancel(C) == 0}")
    assert sp.cancel(C) != 0, f"{name} came out identically zero"
    if idx == (0, 1, 0, 1):
        assert sp.expand(ser - (r**2/3 + r**4/3)) == 0, "C_trtr disagrees with eq:weyl at k = 1"
