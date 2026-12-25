"""The Weyl invariant of the reconstruction, obtained by truncating before contracting.

Contracting the exact Weyl tensor exhausts memory: raising four indices and expanding builds the
full multinomial of a ratio of square roots before anything cancels.  Here each component with all
indices down is first replaced by its Laurent polynomial in r' to a fixed order, and only then are
the indices raised and the contraction performed, so every intermediate stays a polynomial.

Two independent checks are applied to the result: a numerical contraction of the exact, untruncated
components at small r', and the Petrov type D identity, which for a spherically symmetric metric
relates the invariant to the single independent component already verified in
check_weyl_component.py.
"""
import sympy as sp

ORDER = 8                      # truncation order in r' for the components
t, r, th, k = sp.symbols("t r theta k", positive=True)
b = sp.sqrt(1 - k*r**2)
g00 = 1 + 2*(b - 1)/k
X = [t, r, th, sp.Symbol("phi")]

g = sp.Matrix([[g00,      -t*r/b,     0,          0],
               [-t*r/b, -t**2/b**2, 0,          0],
               [0,      0,          -t**2*r**2, 0],
               [0,      0,          0,          -t**2*r**2*sp.sin(th)**2]])
gi = g.inv().applyfunc(sp.cancel)
print("inverse metric done", flush=True)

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
print("Riemann and Ricci done", flush=True)


def weyl(p, m, n, s):
    """C_{pmns}, all indices down, in the convention of check_weyl_component.py."""
    e = sum(g[p, a]*Rud[a][m][n][s] for a in range(4))
    e -= sp.Rational(1, 2)*(g[p, n]*Ric[m][s] - g[p, s]*Ric[m][n]
                            + g[m, s]*Ric[p][n] - g[m, n]*Ric[p][s])
    e += Rs/6*(g[p, n]*g[m, s] - g[p, s]*g[m, n])
    return sp.cancel(sp.together(e))


def zeros4():
    return [[[[sp.Integer(0)]*4 for _ in range(4)] for _ in range(4)] for _ in range(4)]


def fill(C, p, m, n, s, v):
    """Write v into every index image fixed by the antisymmetries and the pair exchange."""
    for a, bb, s1 in ((p, m, 1), (m, p, -1)):
        for c, d, s2 in ((n, s, 1), (s, n, -1)):
            C[a][bb][c][d] = s1*s2*v
            C[c][d][a][bb] = s1*s2*v


PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
exact, nonzero = {}, []
for i, (p, m) in enumerate(PAIRS):
    for (n, s) in PAIRS[i:]:
        v = weyl(p, m, n, s)
        exact[(p, m, n, s)] = v
        if v != 0:
            nonzero.append((p, m, n, s))
print(f"independent components computed: {len(exact)}, of which nonzero: {len(nonzero)}", flush=True)


def trunc(e, n=ORDER):
    return sp.expand(sp.series(sp.cancel(sp.together(e)), r, 0, n).removeO())


def contract(Cval, gival, cut=None):
    """C_{abcd} C^{abcd}, raising one index at a time; cut is applied after every step."""
    def red(e):
        return cut(e) if cut else sp.cancel(e)
    nz = [(a, c) for a in range(4) for c in range(4) if gival[a][c] != 0]
    T = Cval
    for slot in range(4):
        U = zeros4()
        for idx in [(p, m, n, s) for p in range(4) for m in range(4)
                    for n in range(4) for s in range(4)]:
            acc = 0
            for up, lo in nz:
                if idx[slot] != up:
                    continue
                src = list(idx)
                src[slot] = lo
                term = T[src[0]][src[1]][src[2]][src[3]]
                if term != 0:
                    acc += gival[up][lo]*term
            U[idx[0]][idx[1]][idx[2]][idx[3]] = red(acc) if acc != 0 else 0
        T = U
    out = 0
    for p in range(4):
        for m in range(4):
            for n in range(4):
                for s in range(4):
                    if Cval[p][m][n][s] != 0 and T[p][m][n][s] != 0:
                        out += Cval[p][m][n][s]*T[p][m][n][s]
    return red(out)


# ---------------------------------------------------------------- truncated route
Ct = zeros4()
for key in nonzero:
    fill(Ct, *key, trunc(exact[key]))
git = [[trunc(gi[a, c]) if gi[a, c] != 0 else sp.Integer(0) for c in range(4)] for a in range(4)]
print("components and inverse metric truncated", flush=True)

inv = sp.expand(sp.series(contract(Ct, git, cut=lambda e: trunc(e, ORDER)), r, 0, 7).removeO())
inv = sp.simplify(inv)
print()
print("=" * 84)
print("g00. the invariant, truncated before contracting")
print("=" * 84)
print(f"  C_abcd C^abcd = {inv}")
print(f"  depends on theta?  {'YES' if th in inv.free_symbols else 'no'}")
assert th not in inv.free_symbols, "a scalar cannot depend on the polar angle"
assert inv != 0, "the invariant came out identically zero"
assert sp.expand(inv - 4*k**2*r**4/(3*t**4)) == 0, "orders r'^5 and r'^6 do not vanish"

lead = sp.simplify(sp.limit(inv/r**4, r, 0))
print(f"  leading term  : {sp.factor(lead)} r'^4")
print(f"  at r' = 0     : {inv.subs(r, 0)}  (conformally flat at the observer)")
assert inv.subs(r, 0) == 0
assert sp.simplify(lead - 4*k**2/(3*t**4)) == 0, f"unexpected leading coefficient {lead}"

# ---------------------------------------------------------------- numerical control
print()
print("=" * 84)
print("B. numerical contraction of the exact components, no truncation anywhere")
print("=" * 84)
ok = True
for kv, tv, rv, thv in [(1, sp.Rational(7, 5), sp.Rational(1, 20), sp.Rational(3, 5)),
                        (sp.Rational(1, 2), 2, sp.Rational(1, 25), 1),
                        (sp.Rational(3, 2), sp.Rational(9, 10), sp.Rational(1, 30), sp.Rational(11, 10))]:
    sub = {k: kv, t: tv, r: rv, th: thv}
    Cn = zeros4()
    for key in nonzero:
        fill(Cn, *key, sp.N(exact[key].subs(sub), 30))
    gin = [[sp.N(gi[a, c].subs(sub), 30) if gi[a, c] != 0 else sp.Integer(0) for c in range(4)]
           for a in range(4)]
    num = sp.N(contract(Cn, gin, cut=lambda e: sp.N(e, 30)), 30)
    ser = sp.N(inv.subs(sub), 30)
    rel = abs(num - ser)/abs(num)
    tol = float(rv)**(7 - 4)*10          # the series is kept through r'^6
    print(f"  k={float(kv):>4}  t={float(tv):>4}  r'={float(rv):.4f}   "
          f"exact {float(num):.12e}   series {float(ser):.12e}   rel.dev {float(rel):.2e}")
    ok = ok and float(rel) < tol
assert ok, "the truncated series does not reproduce the exact contraction"
print("  the truncated series reproduces the exact contraction within the truncation error.")

# ---------------------------------------------------------------- type D control
print()
print("=" * 84)
print("C. consistency with the single independent component")
print("=" * 84)
Ctrtr = sp.series(exact[(0, 1, 0, 1)], r, 0, 6).removeO()
print(f"  C_trtr  = {sp.expand(Ctrtr)}")
target = k*r**2*(1 + k*r**2)/3
print(f"  claimed = {sp.expand(target)}   (equation eq:weyl of the manuscript)")
assert sp.expand(Ctrtr - target) == 0, "the component disagrees with the manuscript"
psi = sp.simplify(Ctrtr/(2*t**2))       # C_trtr / (g_tt g_rr - g_tr^2) through leading orders
print(f"  48 psi^2 through r'^4 : "
      f"{sp.expand(sp.series(48*psi**2, r, 0, 5).removeO())}")
print(f"  invariant through r'^4: {sp.expand(sp.series(inv, r, 0, 5).removeO())}")
assert sp.simplify(sp.limit(48*psi**2/r**4, r, 0) - lead) == 0, \
    "the type D relation C^2 = 48 psi^2 fails at leading order"
print("  the type D relation holds at leading order, as it must for a spherically symmetric metric.")
