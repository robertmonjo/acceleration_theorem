# -*- coding: utf-8 -*-
"""q_sec(D) for the published projections: the COMPOSITION, not the envelope alone.

`check_envelope_expansive.py` only tests whether the ENVELOPE contracts, and nothing about
`q_sec` follows from that, because the identification is the COMPOSITION

    F(d) = cal_F( u(gamma') ) / sqrt(k) ,   u(gamma') = gamma' Delta(gamma')^alpha ,
    gamma' = sqrt(k) d

and the projection factor `Delta^alpha` has already expanded before the envelope acts.  A
contracting envelope does not make the composition contract.

This script computes `F(d) - d` and `q_sec(d) = -2(F(d)-d)/d^2` over the whole domain, at
k = 1, for the published projections of Corollary cor:mechanisms and Remark rem:envelopes.
"""
import numpy as np

K = 1.0
SQK = np.sqrt(K)
GAMMA_K = np.arccos(1.0 - K / 2.0)          # pi/3 at k = 1
U_STAR = 6 * np.pi * np.sqrt(2) / np.sqrt(32 * np.pi**2 - 36 * np.pi - 81)
BAR = "=" * 78

assert abs(GAMMA_K - np.pi / 3) < 1e-12, GAMMA_K
assert abs(U_STAR - 2.41611332) < 1e-7, U_STAR


def pole_factor(g, g0, E=None):
    """Delta = (1 - gamma'/gamma_0)^{-1} E(gamma'),  item 2 of Corollary cor:mechanisms."""
    base = 1.0 / (1.0 - g / g0)
    return base if E is None else base * E(g)


ENVELOPES = {
    "identity": lambda u: u,
    "arctan u_0=2": lambda u: 2.0 * np.arctan(u / 2.0),
    "artanh u_*": lambda u: U_STAR * np.arctanh(np.clip(u / U_STAR, -1 + 1e-15, 1 - 1e-15)),
}

# (name, gamma_0, alpha, E, reference)
MAPS = [
    ("Monjo 2017  (gamma_0=pi, alpha=1)", np.pi, 1.0, None, "Monjo2017"),
    ("Monjo 2017  (gamma_0=pi/2, alpha=1/2)", np.pi / 2, 0.5, None, "Monjo2017"),
    ("edge pole (gamma_0=gamma_k, alpha=1/2)", GAMMA_K, 0.5, None, "Monjo2018/2024"),
    ("edge pole (gamma_0=gamma_k, alpha=1)", GAMMA_K, 1.0, None, "Monjo2018/2024"),
    ("global CS2023 (gamma_0=2, E=2-cos)", 2.0, 1.0, lambda g: 2 - np.cos(g), "MonjoCS2023"),
]

print(BAR)
print("k = 1,  gamma_k = pi/3 = %.6f,  domain d in (0, gamma_k/sqrt(k))" % GAMMA_K)
print("u_* = %.9f" % U_STAR)
print(BAR)
print()

d = np.linspace(1e-4, GAMMA_K / SQK * 0.999, 4000)
g = SQK * d

rows = []
for name, g0, alpha, E, ref in MAPS:
    Delta = pole_factor(g, g0, E)
    assert np.all(Delta > 0)
    u = g * Delta ** alpha
    for ename, env in ENVELOPES.items():
        if ename == "artanh u_*" and np.max(u) >= U_STAR:
            # the artanh envelope is only defined for u < u_*
            mask = u < U_STAR * (1 - 1e-9)
            if not np.any(mask):
                rows.append((name, ename, "undefined", "", ""))
                continue
            dd, uu = d[mask], u[mask]
            note = "only d < %.4f (u < u_*)" % dd.max()
        else:
            dd, uu = d, u
            note = ""
        F = env(uu) / SQK
        diff = F - dd
        qsec = -2.0 * diff / dd**2
        rows.append((name, ename,
                     "%+.4e" % diff.min(),
                     "%+.4e" % qsec.max(),
                     note))

print("%-44s %-14s %-13s %-13s %s" % ("projection", "envelope", "min F(d)-d", "max q_sec", "note"))
print("-" * 110)
for r in rows:
    print("%-44s %-14s %-13s %-13s %s" % r)

print()
print(BAR)
print("VERDICT")
print(BAR)
ok = True
for name, g0, alpha, E, ref in MAPS:
    Delta = pole_factor(g, g0, E)
    u = g * Delta ** alpha
    for ename, env in ENVELOPES.items():
        mask = u < U_STAR * (1 - 1e-9) if ename == "artanh u_*" else np.ones_like(u, bool)
        if not np.any(mask):
            continue
        F = env(u[mask]) / SQK
        if not np.all(F > d[mask]):
            ok = False
            print("  FAILS:", name, ename)
assert ok, "some published projection does NOT expand"
print("  EVERY published projection has F(d) > d over the whole domain,")
print("  so q_sec(d) < 0 everywhere: they ALL produce acceleration.")
print()
print("  This includes the arctan variant of Monjo 2018, whose envelope")
print("  CONTRACTS: the projection factor expands far more than the envelope contracts.")
print()
print("  => the condition cal_F(u) >= u is SUFFICIENT for q_sec < 0, not NECESSARY.")
print("     It does not separate the published projections: it separates none of them.")
print()
print("  The only real caveat is one of DOMAIN, not of sign: the artanh envelope is")
print("  defined only while u < u_*, so with a pole inside the chart it does not reach")
print("  the edge.")
print("\nALL CHECKS PASSED.")
