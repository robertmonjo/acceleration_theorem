"""Weyl tensor of the angular chart, computed with the *same* formulas the Lean
development uses, so that the Lean target is fixed by a symbolic computation rather than
recalled.

The conventions are literally those of `lean/AccelerationTheorem/Curvature.lean`:

    Gamma^a_bc   = g^{ae}(d_b g_{ec} + d_c g_{eb} - d_e g_{bc})/2
    R^a_bcd      = d_c Gamma^a_db - d_d Gamma^a_cb + Gamma^a_ce Gamma^e_db - Gamma^a_de Gamma^e_cb
    Ric_bd       = R^a_bad
    S            = g^{bd} Ric_bd
    R_abcd       = g_ae R^e_bcd
    C_abcd       = R_abcd - (g_ac Ric_bd - g_ad Ric_bc + g_bd Ric_ac - g_bc Ric_ad)/2
                   + (S/6)(g_ac g_bd - g_ad g_bc)

and the metric is the hyperconical one in the chart `r' = sin(gamma)`, with `k = 1`:

    g = (2 cos g - 1) dt^2 - 2 t sin g dt dg - t^2 dg^2 - t^2 sin^2 g dOmega^2 .

This script also checks the two Christoffel arrays already proved in Lean, and the sign of
`Ric_tt`, which is what separates the Riemann convention from the signature.
"""

import sympy as sp

t, g, th, ph = sp.symbols("t gamma theta phi", real=True, positive=True)
X = [t, g, th, ph]

c, s, sth = sp.cos(g), sp.sin(g), sp.sin(th)

gm = sp.zeros(4, 4)
gm[0, 0] = 2 * c - 1
gm[0, 1] = gm[1, 0] = -t * s
gm[1, 1] = -(t**2)
gm[2, 2] = -(t**2) * s**2
gm[3, 3] = -(t**2) * s**2 * sth**2

gi = sp.simplify(gm.inv())

Gam = [[[sp.S(0)] * 4 for _ in range(4)] for _ in range(4)]
for a in range(4):
    for b in range(4):
        for d in range(4):
            expr = sum(
                gi[a, e]
                * (sp.diff(gm[e, d], X[b]) + sp.diff(gm[e, b], X[d]) - sp.diff(gm[b, d], X[e]))
                for e in range(4)
            )
            Gam[a][b][d] = sp.simplify(expr / 2)

Riem = [[[[sp.S(0)] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
for a in range(4):
    for b in range(4):
        for cc in range(4):
            for d in range(4):
                expr = sp.diff(Gam[a][d][b], X[cc]) - sp.diff(Gam[a][cc][b], X[d])
                expr += sum(
                    Gam[a][cc][e] * Gam[e][d][b] - Gam[a][d][e] * Gam[e][cc][b]
                    for e in range(4)
                )
                Riem[a][b][cc][d] = sp.simplify(expr)

Ric = sp.Matrix(4, 4, lambda b, d: sp.simplify(sum(Riem[a][b][a][d] for a in range(4))))
S = sp.simplify(sum(gi[b, d] * Ric[b, d] for b in range(4) for d in range(4)))


def rdown(a, b, cc, d):
    return sp.simplify(sum(gm[a, e] * Riem[e][b][cc][d] for e in range(4)))


def weyl(a, b, cc, d):
    expr = rdown(a, b, cc, d)
    expr -= (
        gm[a, cc] * Ric[b, d]
        - gm[a, d] * Ric[b, cc]
        + gm[b, d] * Ric[a, cc]
        - gm[b, cc] * Ric[a, d]
    ) / 2
    expr += S / 6 * (gm[a, cc] * gm[b, d] - gm[a, d] * gm[b, cc])
    return sp.simplify(expr)


# --- the Christoffel array already proved in Lean --------------------------------------
D = c * (2 - c)
lean_Gam = {
    (0, 1, 1): t * (1 - c) / D,
    (0, 2, 2): t * (1 - c) * s**2 / D,
    (0, 3, 3): t * (1 - c) * s**2 * sth**2 / D,
    (1, 0, 1): 1 / t,
    (1, 1, 0): 1 / t,
    (1, 1, 1): s * (c - 1) / D,
    (1, 2, 2): -(s * (c**2 - c + 1)) / D,
    (1, 3, 3): -(s * (c**2 - c + 1) * sth**2) / D,
    (2, 0, 2): 1 / t,
    (2, 2, 0): 1 / t,
    (2, 1, 2): c / s,
    (2, 2, 1): c / s,
    (2, 3, 3): -sth * sp.cos(th),
    (3, 0, 3): 1 / t,
    (3, 3, 0): 1 / t,
    (3, 1, 3): c / s,
    (3, 3, 1): c / s,
    (3, 2, 3): sp.cos(th) / sth,
    (3, 3, 2): sp.cos(th) / sth,
}
for a in range(4):
    for b in range(4):
        for d in range(4):
            claim = lean_Gam.get((a, b, d), sp.S(0))
            assert sp.simplify(Gam[a][b][d] - claim) == 0, ("Gamma", a, b, d, Gam[a][b][d])
print("Christoffel: all 64 components agree with the array proved in Lean")

# --- the scalar and the Ricci sign -----------------------------------------------------
print("S      =", sp.simplify(S))
print("Ric_tt =", sp.simplify(Ric[0, 0]))
S0 = sp.simplify(sp.limit(S, g, 0))
print("S(gamma->0) =", S0)
assert sp.simplify(S0 - (-6 / t**2)) == 0, S0

# --- the Weyl component ----------------------------------------------------------------
C0101 = weyl(0, 1, 0, 1)
target = s**2 / (3 * c * (2 - c))
print("C_tgtg =", sp.simplify(C0101))
print("target =", sp.simplify(target))
assert sp.simplify(C0101 - target) == 0, sp.simplify(C0101)
print("C_tgtg agrees with the closed form of the manuscript")

# the sign: positive on the admissible chart, where cos(gamma) > 1/2
val = float(C0101.subs({g: 0.4}))
assert val > 0, val
print("C_tgtg > 0 on the admissible chart")

# Ricci in closed form, the array the Lean module proves
lean_Ric = {
    (1, 1): 2 / (c * (2 - c)),
    (2, 2): -(s**2 * (c**2 - 4 * c + 1)) / (c**2 * (2 - c) ** 2),
    (3, 3): -(s**2 * (c**2 - 4 * c + 1) * sth**2) / (c**2 * (2 - c) ** 2),
}
for b in range(4):
    for d in range(4):
        claim = lean_Ric.get((b, d), sp.S(0))
        assert sp.simplify(Ric[b, d] - claim) == 0, ("Ric", b, d, sp.simplify(Ric[b, d]))
print("Ricci: all 16 components agree with the array proved in Lean")

assert sp.simplify(S - 2 * (c**2 - 6 * c + 2) / (t**2 * c**2 * (2 - c) ** 2)) == 0
print("the scalar agrees with the closed form proved in Lean")

# the tensor is t independent, which is the point of the chart
assert sp.simplify(sp.diff(C0101, t)) == 0, "C_tgtg depen de t"
print("C_tgtg es independent de t")

# --- back to the r' chart of Appendix A.2 ----------------------------------------------
# r' = sin(gamma), so dr' = cos(gamma) dgamma and C_{t r t r} = C_{t g t g} / cos^2 gamma.
rp = sp.symbols("rprime", positive=True)
C_trtr = sp.simplify((C0101 / c**2).rewrite(sp.cos))
C_trtr = sp.simplify(C_trtr.subs(sp.sin(g), rp).subs(sp.cos(g), sp.sqrt(1 - rp**2)))
ser = sp.series(C_trtr, rp, 0, 6).removeO()
print("C_trtr (serie) =", sp.expand(ser))
a2_corrected = sp.Rational(1, 3) * rp**2 * (1 + rp**2)
print("A.2 with the sign corrected, k=1 =", sp.expand(a2_corrected))
assert sp.simplify(sp.expand(ser - a2_corrected)) == 0, sp.expand(ser - a2_corrected)
print("agrees EXACTLY to O(r'^6): the magnitude in A.2 is right, the sign is not")
