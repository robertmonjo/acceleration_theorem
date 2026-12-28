# -*- coding: utf-8 -*-
"""Which published envelopes are expansive, F(u) >= u, and which are not.

The Lean formalisation (`lean/AccelerationTheorem/ProjectionFactor.lean`,
`expansive_of_envelope`) proves the sign of the secant at every finite distance when the
envelope does not contract.  Definition def:projfactor does not contain that condition, and
adding it would leave out one of the published projections.  This script checks which ones
satisfy it.

Class of Remark rem:envelopes:     F(u) = u_0 * trig^{-1}(u / u_0)
  trig = identity (u_0 -> inf)   ->  F(u) = u            Monjo 2017 and Monjo 2018
  trig = tan,  trig^{-1} = arctan ->  F(u) = u_0 arctan(u/u_0)   Monjo 2018, u_0 = 2
  trig = tanh, trig^{-1} = artanh ->  F(u) = u_0 artanh(u/u_0)   Monjo and Campoamor-Stursberg 2023, u_0 = i u_*
"""
import numpy as np

BAR = "=" * 76
US = np.array([0.05, 0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5])
U0_2 = 2.0
U0_STAR = 6 * np.pi * np.sqrt(2) / np.sqrt(32 * np.pi**2 - 36 * np.pi - 81)

print(BAR)
print("u_* of the artanh variant (Remark rem:envelopes and Appendix app:ledger):", "%.9f" % U0_STAR)
print(BAR)
assert abs(U0_STAR - 2.41611332) < 1e-7, U0_STAR

print()
print("%-28s %-10s %s" % ("envelope", "u_0", "F(u) - u  over u = %s" % US.tolist()))
print("-" * 76)

ident = US.copy()
print("%-28s %-10s %s" % ("identity", "inf", np.round(ident - US, 5).tolist()))
assert np.all(ident - US >= -1e-15)

for u0 in (U0_2, U0_STAR):
    arct = u0 * np.arctan(US / u0)
    print("%-28s %-10.6f %s" % ("u_0 arctan(u/u_0)", u0, np.round(arct - US, 5).tolist()))
    assert np.all(arct - US <= 1e-15), "arctan should contract"

for u0 in (U0_2, U0_STAR):
    art = u0 * np.arctanh(US / u0)
    print("%-28s %-10.6f %s" % ("u_0 artanh(u/u_0)", u0, np.round(art - US, 5).tolist()))
    assert np.all(art - US >= -1e-15), "artanh should expand"

print()
print(BAR)
print("VERDICT")
print(BAR)
print("  identity             F(u) = u        -> does NOT contract (limiting case)")
print("  u_0 arctan(u/u_0)    F(u) < u        -> CONTRACTS")
print("  u_0 artanh(u/u_0)    F(u) > u        -> EXPANDS")
print()
print("  => the condition F(u) >= u cannot go into Definition def:projfactor: it would")
print("     throw out the arctan variant of Monjo 2018. It is a hypothesis of the")
print("     finite-distance sign of the secant, and of nothing else.")
print()
print("  Note: a contracting envelope does NOT make the identification contract. The")
print("  projection factor has already pushed u above gamma'; the net sign at finite")
print("  distance depends on both, which is why that sign is conditional.")

# limiting case: for large u_0, arctan approaches the identity from below
u0_big = 1e6
arct_big = u0_big * np.arctan(US / u0_big)
assert np.all(arct_big - US <= 1e-15)
assert np.max(np.abs(arct_big - US)) < 1e-6
print()
print("  And the limit u_0 -> inf recovers the identity from below: max deviation %.2e"
      % np.max(np.abs(arct_big - US)))
print("\nALL CHECKS PASSED.")
