"""Ricci scalar of the reconstruction, in closed form, and the k selection.  Unbuffered, and with
simplification deferred to the end so it finishes in seconds rather than minutes.
"""
import sympy as sp

t, r, th, ph, k, q0 = sp.symbols("t r theta phi k q_0", positive=True)
b = sp.sqrt(1 - k*r**2)
g00 = 1 + 2*(b - 1)/k
X = [t, r, th, ph]

g = sp.Matrix([[g00,       -t*r/b,     0,          0],
               [-t*r/b,  -t**2/b**2, 0,          0],
               [0,       0,          -t**2*r**2, 0],
               [0,       0,          0,          -t**2*r**2*sp.sin(th)**2]])
print("metric set up; determinant =", sp.cancel(sp.simplify(g.det())))
gi = g.inv()
gi = gi.applyfunc(sp.cancel)

dg = [[[sp.diff(g[m, n], X[l]) for l in range(4)] for n in range(4)] for m in range(4)]
G = [[[sp.cancel(sum(gi[a_, l]*(dg[l][m][n] + dg[l][n][m] - dg[m][n][l]) for l in range(4))/2)
       for n in range(4)] for m in range(4)] for a_ in range(4)]
print("Christoffels done")

def Ric(m, n):
    e = sum(sp.diff(G[l][m][n], X[l]) - sp.diff(G[l][m][l], X[n]) for l in range(4))
    e += sum(G[l][l][s]*G[s][m][n] - G[l][n][s]*G[s][m][l] for l in range(4) for s in range(4))
    return sp.cancel(sp.together(e))

Rmn = [[Ric(m, n) for n in range(4)] for m in range(4)]
print("Ricci tensor done")
R = sp.cancel(sp.together(sum(gi[m, n]*Rmn[m][n] for m in range(4) for n in range(4))))
R = sp.simplify(R)
print()
print("=" * 80)
print("R(t,r') =", R)
R0 = sp.simplify(R.subs(r, 0))
print("at the observer r'=0 :", R0)
print("times t^2            :", sp.simplify(R0*t**2), "   (H_0 = 1/t, so R = that times H_0^2)")
print("equals -6k ?          ", sp.simplify(R0*t**2 + 6*k) == 0)
assert sp.simplify(R0*t**2 + 6*k) == 0, "R(t,0) != -6k/t^2"
print()
print("flat FLRW comparator: R = -6(1-q_0)H_0^2; with q_base = 0, R = -6 H_0^2")
print("equating -6k = -6  =>  k = 1")
print()
print("and the Raychaudhuri contraction, with U = d_t/sqrt(g00):")
RUU = sp.simplify(Rmn[0][0]/g00)
print("R_{mu nu} U^mu U^nu =", RUU)
assert sp.simplify(RUU) == 0, "R_UU != 0"
print("  [asserts: R(t,0) = -6k/t^2 i R_UU = 0]")
