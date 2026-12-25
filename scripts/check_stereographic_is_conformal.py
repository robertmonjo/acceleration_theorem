# -*- coding: utf-8 -*-
"""The stereographic map is the only rotationally symmetric conformal chart of the slice.

Each classical azimuthal projection is the solution of a different normalisation, and the
normalisations are mutually exclusive: a chart can preserve angles, or areas, or radial arc
length, but not two of them at once, because the slice is not flat. The question is which of
those an observer has reason to prefer, and the answer is not a matter of taste here: an
observation is a direction, so the datum the observer actually holds is an angle on the sky.

Part A integrates the conformality condition. Writing the slice as `dr^2 + (R sin(r/R))^2
dOmega^2` and the image as `drho^2 + rho^2 dOmega^2`, a radial chart `r -> rho(r)` is conformal
exactly when the radial and transverse stretches agree,

    rho'(r) = rho(r) / (R sin(r/R)) ,

a separable equation whose solution is `rho = C tan(r/2R)` and nothing else. So the stereographic
map is not one conformal chart among several: up to the scale `C` it is **the** one.

Part B solves the competing normalisations from the same setup, to show they select the other
classical maps: equal transverse length gives the orthographic, equal area the Lambert, equal
radial length the equidistant. None of them preserves angles.

Part C places the stereographic inside the one-parameter family of the corpus. The perspective
factor with pole at `y^4 = -zeta nu t_0` is a central projection, the stereographic being the
member whose pole sits at the antipode, `zeta = 1`. Since `c_1 = alpha/(1+zeta)` on that family
and `zeta in (-1,1]`, the stereographic is the endpoint that **minimises** `c_1`, hence the member
that attributes the least apparent acceleration to the chart.
"""
import sympy as sp

r, R, C = sp.symbols("r R C", positive=True)
rho = sp.Function("rho")

print("=" * 78)
print("A. Conformality has one rotationally symmetric solution")
print("=" * 78)
print("   slice   dr^2 + (R sin(r/R))^2 dOmega^2")
print("   image   drho^2 + rho^2 dOmega^2")
print("   conformal  <=>  rho'(r) = rho(r)/(R sin(r/R))")
print()

ode = sp.Eq(sp.Derivative(rho(r), r), rho(r) / (R * sp.sin(r / R)))
sol = sp.dsolve(ode, rho(r))
print("   dsolve:  %s" % sol)

# the closed form, and the check that it is the stereographic
cand = C * sp.tan(r / (2 * R))
resid = sp.simplify(sp.diff(cand, r) - cand / (R * sp.sin(r / R)))
print("   residual of rho = C tan(r/2R):  %s" % resid)
assert resid == 0

# normalised at the observer: rho'(0) = 1 fixes C = 2R
Cval = sp.solve(sp.Eq(sp.limit(sp.diff(cand, r), r, 0), 1), C)[0]
print("   rho'(0) = 1  =>  C = %s,  so rho(r) = 2R tan(r/2R)" % Cval)
assert sp.simplify(Cval - 2 * R) == 0

print()
print("   uniqueness: the equation is separable, d rho/rho = dr/(R sin(r/R)), so the")
print("   solution is unique up to the single constant C, which the normalisation fixes.")

print()
print("=" * 78)
print("B. The other classical maps solve other normalisations, none about angles")
print("=" * 78)

d = sp.Symbol("d", positive=True)
gam = d / R
TABLE = [
    ("preserve angles           (conformal)", 2 * R * sp.tan(gam / 2), "stereographic"),
    ("preserve transverse length", R * sp.sin(gam), "orthographic"),
    ("preserve area", 2 * R * sp.sin(gam / 2), "Lambert, equal area"),
    ("preserve radial arc length", d, "equidistant"),
    ("straight lines from the centre", R * sp.tan(gam), "gnomonic"),
]
print("   %-40s %s" % ("normalisation", "chart"))
print("   " + "-" * 64)
for norm, F, name in TABLE:
    ser = sp.series(F, d, 0, 2).removeO()
    assert sp.simplify(ser.coeff(d, 1) - 1) == 0, name
    print("   %-40s %s" % (norm, name))

# conformality fails for each of the others: compare the two stretches
print()
print("   the conformal defect rho'(r) - rho(r)/(R sin(r/R)), at leading order:")
for norm, F, name in TABLE:
    defect = sp.simplify(sp.diff(F, d) - F / (R * sp.sin(gam)))
    lead = sp.simplify(sp.series(defect, d, 0, 3).removeO())
    flag = "ZERO" if sp.simplify(defect) == 0 else str(lead)
    print("      %-22s %s" % (name, flag))
    if name == "stereographic":
        assert sp.simplify(defect) == 0
    else:
        assert sp.simplify(defect) != 0

print()
print("=" * 78)
print("C. Where the stereographic sits in the family of the corpus")
print("=" * 78)

g, zeta, al = sp.symbols("gamma zeta alpha", positive=True)
Delta = (1 + zeta) / (sp.cos(g) + zeta)
print("   perspective factor  Delta = (1+zeta)/(cos gamma + zeta),  pole at y^4 = -zeta nu t_0")

# the stereographic is the central projection from the antipode: pole at zeta = 1
ster = sp.simplify(sp.series(g * Delta.subs(zeta, 1), g, 0, 3).removeO())
print("   at zeta = 1 the pole is the antipode; gamma Delta = %s" % ster)

c1 = al / (1 + zeta)
print()
print("   c_1 = alpha/(1+zeta) on the family, with zeta in (-1,1]")
print("      zeta -> -1^+   c_1 -> +oo")
print("      zeta = 0       c_1 = %s   (pole at the centre: gnomonic)" % c1.subs(zeta, 0))
print("      zeta = 1       c_1 = %s   (pole at the antipode: stereographic)" % c1.subs(zeta, 1))
dc1 = sp.simplify(sp.diff(c1, zeta))
print()
print("   dc_1/dzeta = %s < 0, so c_1 decreases in zeta and the endpoint zeta = 1" % dc1)
print("   is its minimum on the family: c_1 >= alpha/2.")
assert sp.simplify(dc1 + al / (1 + zeta) ** 2) == 0
for zv in [-0.9, -0.5, 0.0, 0.5, 0.999]:
    assert float(c1.subs({al: 1, zeta: zv})) > float(c1.subs({al: 1, zeta: 1}))

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   The property that singles the stereographic out is conformality, and it is")
print("   unique: the condition is a separable first-order equation with one solution,")
print("   rho = 2R tan(r/2R). It is the chart that preserves the angles an observer")
print("   measures, and within the central-projection family of the corpus it is the")
print("   antipodal member, zeta = 1, which minimises c_1 at alpha/2.")
print()
print("ALL CHECKS PASSED.")
