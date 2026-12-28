# -*- coding: utf-8 -*-
"""The Weyl tensor of the reconstruction by an INDEPENDENT route: Cartan structure equations.

No proof assistant carries Lorentzian geometry (checked: Mathlib reaches Riemannian metrics
without curvature; Isabelle's AFP has only Schutz's causal axioms). And switching computer
algebra system attacks the wrong risk: **the likely error is not in sympy**, but in the
indices, the signature and the conventions.

So everything is recomputed here by a DIFFERENT PATH and compared with
`check_weyl_component.py` and `check_weyl_invariant.py`:

  route A (the direct one):    metric -> Christoffel -> Riemann -> Ricci -> Weyl
  route B (this one):        orthonormal coframe -> dtheta^a -> connection -> Omega^a_b -> Weyl

They share no intermediate step. Route B computes no Christoffel symbol at all.

TWO implementation controls before touching the metric:
  - Schwarzschild: Kretschmann = 48 M^2 / r^6, Ricci = 0
  - flat FLRW:     Weyl identically zero

And one precaution: **the connection is not written from any remembered formula**. The
first structure equation  dtheta^a + omega^a_b ^ theta^b = 0  is imposed with omega_{ab}
antisymmetric, and the linear system is SOLVED. No sign convention can slip in that way.
"""
import sympy as sp

BAR = "=" * 78
ETA = sp.diag(1, -1, -1, -1)          # signature (+,-,-,-), that of the manuscript


# ----------------------------------------------------------------------------------
# minimal differential forms on 4 coordinates
# ----------------------------------------------------------------------------------
def d_of_oneform(comp, X):
    """Exterior derivative of a 1-form given by components: (dw)_{mu nu}."""
    n = len(X)
    return sp.Matrix(n, n, lambda m, v: sp.diff(comp[v], X[m]) - sp.diff(comp[m], X[v]))


def to_frame_2form(F, Einv):
    """Components of a 2-form in the coframe basis: F_{ab} = Einv^T F Einv."""
    return sp.simplify(Einv.T * F * Einv)


# ----------------------------------------------------------------------------------
# via B: Cartan
# ----------------------------------------------------------------------------------
def cartan_curvature(E, X, simp=sp.simplify):
    """E: 4x4 matrix with E[a, mu] = components of the coframe theta^a in dx^mu.

    Torna (R_{abcd}, Ric_{ab}, Rscalar, C_{abcd}) en la base ORTONORMAL.
    """
    n = 4
    Einv = simp(E.inv())           # dx^mu = Einv[mu, a] theta^a

    # --- 1) dtheta^a in coframe components ---------------------------------------
    dth = []
    for a in range(n):
        F = d_of_oneform([E[a, m] for m in range(n)], X)
        dth.append(to_frame_2form(F, Einv))

    # --- 2) the connection, SOLVED FOR, not recalled -----------------------------
    # unknowns w[a][b][c] = omega_{abc} with a < b ; omega_{ba c} = -omega_{ab c}
    w = {}
    unknowns = []
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(n):
                s = sp.Symbol("w_%d%d%d" % (a, b, c))
                w[(a, b, c)] = s
                unknowns.append(s)

    def omega_low(a, b, c):
        if a == b:
            return sp.Integer(0)
        return w[(a, b, c)] if a < b else -w[(b, a, c)]

    def omega_mixed(a, b, c):
        """omega^a_{b c} = eta^{aa} omega_{ab c}, with eta diagonal."""
        return ETA[a, a] * omega_low(a, b, c)

    eqs = []
    for a in range(n):
        for b in range(n):
            for c in range(b + 1, n):
                # (dtheta^a)_{bc} + omega^a_{cb} - omega^a_{bc} = 0
                eqs.append(sp.Eq(dth[a][b, c] + omega_mixed(a, c, b) - omega_mixed(a, b, c), 0))
    sol = sp.solve(eqs, unknowns, dict=True)
    assert len(sol) == 1, "the connection is undetermined: %d solutions" % len(sol)
    sol = sol[0]

    def om_low(a, b, c):
        return simp(omega_low(a, b, c).subs(sol))

    def om_mix(a, b, c):
        return simp(omega_mixed(a, b, c).subs(sol))

    # --- 3) second structure equation --------------------------------------------
    # Omega^a_b = d omega^a_b + omega^a_c ^ omega^c_b ,  R^a_{bcd} = (Omega^a_b)_{cd}
    Rud = [[[[sp.Integer(0)] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            # omega^a_b as a 1-form in COORDINATES: omega^a_{b c} theta^c
            comp = [simp(sum(om_mix(a, b, c) * E[c, m] for c in range(n))) for m in range(n)]
            dW = d_of_oneform(comp, X)
            dW_f = to_frame_2form(dW, Einv)
            for c in range(n):
                for e in range(n):
                    wedge = sum(om_mix(a, u, c) * om_mix(u, b, e)
                                - om_mix(a, u, e) * om_mix(u, b, c) for u in range(n))
                    Rud[a][b][c][e] = simp(dW_f[c, e] + wedge)

    Rlow = [[[[simp(ETA[a, a] * Rud[a][b][c][e]) for e in range(n)] for c in range(n)]
             for b in range(n)] for a in range(n)]
    Ric = [[simp(sum(Rud[a][b][a][e] for a in range(n))) for e in range(n)] for b in range(n)]
    Rs = simp(sum(ETA[b, b] * Ric[b][b] for b in range(n)))

    def C(a, b, c, e):
        out = Rlow[a][b][c][e]
        out -= sp.Rational(1, 2) * (ETA[a, c] * Ric[b][e] - ETA[a, e] * Ric[b][c]
                                    + ETA[b, e] * Ric[a][c] - ETA[b, c] * Ric[a][e])
        out += Rs / sp.Integer(6) * (ETA[a, c] * ETA[b, e] - ETA[a, e] * ETA[b, c])
        return simp(out)

    Cl = [[[[C(a, b, c, e) for e in range(n)] for c in range(n)] for b in range(n)]
          for a in range(n)]
    return Rlow, Ric, Rs, Cl


def invariant(T):
    """T_{abcd} T^{abcd} with eta diagonal: each index is raised with its own sign."""
    n = 4
    tot = sp.Integer(0)
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for e in range(n):
                    s = ETA[a, a] * ETA[b, b] * ETA[c, c] * ETA[e, e]
                    tot += s * T[a][b][c][e] ** 2
    return sp.simplify(tot)


# ==================================================================================
# CONTROL 1: Schwarzschild
# ==================================================================================
print(BAR)
print("CONTROL 1  Schwarzschild:  Ricci = 0  and  Kretschmann = 48 M^2 / r^6")
print(BAR)
t, r, th, ph, M = sp.symbols("t r theta phi M", positive=True)
f = 1 - 2 * M / r
E_schw = sp.Matrix([[sp.sqrt(f), 0, 0, 0],
                    [0, 1 / sp.sqrt(f), 0, 0],
                    [0, 0, r, 0],
                    [0, 0, 0, r * sp.sin(th)]])
Rl, Ric, Rs, Cl = cartan_curvature(E_schw, [t, r, th, ph])
ric_max = max(sp.simplify(Ric[i][j]) != 0 for i in range(4) for j in range(4))
print("  any nonzero Ric_ab?", bool(ric_max))
assert not ric_max, "Schwarzschild should be Ricci-flat"
kre = invariant(Rl)
print("  Kretschmann =", sp.simplify(kre))
assert sp.simplify(kre - 48 * M**2 / r**6) == 0, "wrong Kretschmann scalar"
print("  agrees with 48 M^2 / r^6   OK")

# ==================================================================================
# CONTROL 2: flat FLRW, Weyl identically zero
# ==================================================================================
print()
print(BAR)
print("CONTROL 2  flat FLRW:  Weyl identically zero")
print(BAR)
x, y, z = sp.symbols("x y z", real=True)
a = sp.Function("a", positive=True)(t)
E_flrw = sp.Matrix([[1, 0, 0, 0],
                    [0, a, 0, 0],
                    [0, 0, a, 0],
                    [0, 0, 0, a]])
_, _, _, Cf = cartan_curvature(E_flrw, [t, x, y, z])
nz = [(i, j, k2, l) for i in range(4) for j in range(4) for k2 in range(4) for l in range(4)
      if sp.simplify(Cf[i][j][k2][l]) != 0]
print("  non-vanishing Weyl components:", len(nz))
assert not nz, "the Weyl tensor of flat FLRW should be zero"
print("  Weyl = 0   OK")

# ==================================================================================
# THE RECONSTRUCTION, by the Cartan route
# ==================================================================================
print()
print(BAR)
print("THE RECONSTRUCTION  (k = 1, t_0 = 1), orthonormal coframe")
print(BAR)
rr = sp.Symbol("r", positive=True)
k = sp.Integer(1)
b = sp.sqrt(1 - k * rr**2)
g00 = 1 + 2 * (b - 1) / k
# g = g00 dt^2 - (2 t r / b) dt dr - (t^2/b^2) dr^2 - t^2 r^2 dOmega^2
# completing the square in dt:  N^2 = g00 + r^2  (the ADM lapse)
lapse2 = sp.simplify(g00 + rr**2)
E_rec = sp.Matrix([[sp.sqrt(g00), -t * rr / (sp.sqrt(g00) * b), 0, 0],
                   [0, t * sp.sqrt(lapse2) / (b * sp.sqrt(g00)), 0, 0],
                   [0, 0, t * rr, 0],
                   [0, 0, 0, t * rr * sp.sin(th)]])

# check that the coframe reproduces the manuscript metric EXACTLY
g_manuscrit = sp.Matrix([[g00, -t * rr / b, 0, 0],
                         [-t * rr / b, -t**2 / b**2, 0, 0],
                         [0, 0, -t**2 * rr**2, 0],
                         [0, 0, 0, -t**2 * rr**2 * sp.sin(th)**2]])
g_coframe = sp.simplify(E_rec.T * ETA * E_rec)
diff = sp.simplify(g_coframe - g_manuscrit)
print("  does the coframe reproduce eq:metric?", diff == sp.zeros(4, 4))
assert diff == sp.zeros(4, 4), "the coframe does NOT reproduce the manuscript metric"

Rl2, Ric2, Rs2, Cl2 = cartan_curvature(E_rec, [t, rr, th, ph])
inv_cartan = invariant(Cl2)
print("  Weyl invariant (Cartan):")
ser = sp.series(sp.simplify(inv_cartan), rr, 0, 8).removeO()
print("    series at the observer:", sp.expand(ser))

# ==================================================================================
# COMPARISON with the Christoffel route
# ==================================================================================
print()
print(BAR)
print("COMPARISON with eq:weylinv of the manuscript:  C C = (4 k^2/3) r^4 / t^4 + O(r^7)")
print(BAR)
expected = sp.Rational(4, 3) * k**2 * rr**4 / t**4
leading = sp.simplify(sp.expand(ser).coeff(rr, 4))
print("  coefficient of r^4 (Cartan):", sp.simplify(leading))
print("  expected                   :", sp.simplify(expected.coeff(rr, 4)))
assert sp.simplify(leading - expected.coeff(rr, 4)) == 0, "the leading term does NOT agree"
print("  AGREES")

# ==================================================================================
# CONTROL 3 and CALIBRATION: which sign convention does each route use?
# ==================================================================================
print()
print(BAR)
print("CONTROL 3  the sign convention, calibrated against the manuscript itself")
print(BAR)
print("  Two signs fixed by the conventions of the paper (Appendix app:ricci):")
print("     R_FLRW = -6(1-q)H^2   and   R(t,0) = -6k/t^2")
tt, xx, yy, zz = sp.symbols("t x y z", real=True)
af = sp.Function("a", positive=True)(tt)
Hf = sp.diff(af, tt) / af
qf = -sp.diff(af, tt, 2) * af / sp.diff(af, tt) ** 2
expected_flrw = sp.simplify(-6 * (1 - qf) * Hf ** 2)
E_f = sp.Matrix([[1, 0, 0, 0], [0, af, 0, 0], [0, 0, af, 0], [0, 0, 0, af]])
_, _, R_cartan_flrw, _ = cartan_curvature(E_f, [tt, xx, yy, zz])
ok_flrw = sp.simplify(R_cartan_flrw - expected_flrw) == 0
print("  does Cartan reproduce R_FLRW = -6(1-q)H^2 ?", ok_flrw)
assert ok_flrw, "Cartan does not reproduce the FLRW identity of the manuscript"

R_obs = sp.simplify(sp.limit(sp.simplify(Rs2), rr, 0))
print("  Cartan gives R(t,0) =", R_obs, "  and the manuscript says -6k/t^2 =", -6 * k / t ** 2)
assert sp.simplify(R_obs + 6 * k / t ** 2) == 0, "Cartan does not reproduce R(t,0) of the manuscript"
print("  => the Cartan route uses THE SAME convention as Appendix app:ricci.")
print("     (and as `check_ricci_base.py`, which asserts R(t,0) = -6k/t^2)")

# ==================================================================================
# THE COMPONENT, against eq:weyl
# ==================================================================================
print()
print(BAR)
print("C_{trtr}: THE CARTAN ROUTE AGAINST eq:weyl")
print(BAR)
Cc = sp.Integer(0)
for aa in range(4):
    for bb in range(4):
        for cc in range(4):
            for dd in range(4):
                Cc += E_rec[aa, 0] * E_rec[bb, 1] * E_rec[cc, 0] * E_rec[dd, 1] * Cl2[aa][bb][cc][dd]
Cc = sp.simplify(Cc)
ser_c = sp.expand(sp.series(Cc, rr, 0, 5).removeO())
print("  Cartan                       : C_trtr =", ser_c)
print("  eq:weyl, Appendix app:weyl   : C_trtr =", sp.expand(rr**2 / 3 + rr**4 / 3))
print("  difference                   :", sp.expand(ser_c - (rr**2 / 3 + rr**4 / 3)))
assert sp.expand(ser_c - (rr**2 / 3 + rr**4 / 3)) == 0, "Cartan does not reproduce eq:weyl"
print("  => THEY AGREE, term by term.")

print()
print(BAR)
print("VERDICT")
print(BAR)
print("  VERIFIED by an independent route (Cartan, with no Christoffel symbols):")
print("    - Weyl invariant, leading term (4k^2/3) r^4/t^4          AGREES")
print("    - C_trtr = +(k/3) r'^2 (1 + k r'^2)                      AGREES")
print("    - R(t,0) = -6k/t^2 and R_FLRW = -6(1-q)H^2               AGREE")
print("    - Weyl != 0, so the reconstruction is not conformally flat: STANDS")
print("\nALL CHECKS PASSED.")
