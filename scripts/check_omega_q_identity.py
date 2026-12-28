"""Is Omega_m = 2(1+q_0)/3 a result about the reconstruction, or an identity of the comparator?

The relation is quoted in the manuscript as the projection-free content of the second-order
matching.  This script asks the prior question: how much of it is already true of any flat
Friedmann comparator with no radiation, before any reconstruction is mentioned.
"""
import sympy as sp

Om, Or, OL, q, c1, c2 = sp.symbols("Omega_m Omega_r Omega_Lambda q_0 c_1 c_2", real=True)

print("=" * 90)
print("A. the comparator alone, with no reconstruction anywhere in sight")
print("=" * 90)
print("  For a flat Friedmann model with pressureless, radiation and constant components,")
print("      q_0 = Omega_m/2 + Omega_r - Omega_Lambda ,      Omega_m + Omega_r + Omega_Lambda = 1 .")
q_of = Om/2 + Or - OL
closed = sp.solve(sp.Eq(Om + Or + OL, 1), OL)[0]
q_flat = sp.simplify(q_of.subs(OL, closed))
print(f"  Eliminating Omega_Lambda:   q_0 = {sp.nsimplify(q_flat)}")
sol = sp.solve(sp.Eq(q, q_flat.subs(Or, 0)), Om)[0]
print(f"  and setting Omega_r = 0:    Omega_m = {sp.nsimplify(sol)}")
assert sp.simplify(sol - sp.Rational(2, 3)*(1 + q)) == 0
print()
print("  So Omega_m = 2(1+q_0)/3 holds for EVERY spatially flat Friedmann model without")
print("  radiation.  It is a textbook identity of the comparator, not a statement about any")
print("  particular spacetime being compared with it.")

print()
print("=" * 90)
print("B. the same relation as the manuscript reaches it")
print("=" * 90)
k = sp.Symbol("k", positive=True)
Om_a = 2 - 2*k/3 + 4*c2 - 8*c1**2           # eq:densities, optical base
Or_a = 6*c1**2 - c1 + (k - 2)/2 - 3*c2
locus = sp.solve(sp.Eq(Or_a, 0), c2)[0]
Om_l = sp.simplify(Om_a.subs(c2, locus))
print(f"  attributed:  Omega_m = {sp.expand(Om_a)},  Omega_r = {sp.expand(Or_a)}")
print(f"  Omega_r = 0  =>  c_2 = {sp.nsimplify(locus)}  =>  Omega_m = {sp.nsimplify(Om_l)}")
print(f"  and with q_app = -2c_1:  Omega_m = {sp.nsimplify(sp.simplify(Om_l.subs(c1, -q/2)))}")
assert sp.simplify(Om_l.subs(c1, -q/2) - sp.Rational(2, 3)*(1 + q)) == 0
print()
print("  The same relation, reached through the reconstruction.  Since part A derives it without")
print("  the reconstruction at all, the agreement is a CONSISTENCY CHECK, not a prediction:")
print("  it shows that the matching of Section sec:densities is compatible with the comparator it uses.")

print()
print("=" * 90)
print("C. what is then the content, if the relation is not it")
print("=" * 90)
print("  Two things survive, and neither is the relation itself.")
print()
print("  (i) That q_app is produced at all, and its value.  The comparator identity says what")
print("      Omega_m must be GIVEN q_0; it says nothing about where q_0 comes from.  The")
print("      theorem says q_app = -2c_1, that c_1 is a coefficient of the radial identification")
print("      and not of the dynamics, and that its sign is forced.  That is the result.")
print()
print("  (ii) That the reconstruction lands on the locus at all.  Nothing obliges an")
print("      inhomogeneous geometry matched to a Friedmann comparator to have a consistent")
print("      Omega_r; the manuscript imposes Omega_r = 0 as a declared bridge, and the")
print("      attributed radiation is then the vertical distance from the locus.")
print()
Om_free = sp.simplify(Om_a.subs(c1, -q/2))
print(f"  Off the locus the relation fails: Omega_m = {sp.nsimplify(sp.expand(Om_free))},")
print("  which still contains c_2.  So the relation is the bridge assumption restated in")
print("  observables, and quoting it as a prediction of the geometry would overclaim.")
assert c2 in Om_free.free_symbols
assert sp.expand(Om_free - (2 - 2*k/3 + 4*c2 - 2*q**2)) == 0     # the manuscript's off-locus form
print()
print("ALL CHECKS PASSED.")
