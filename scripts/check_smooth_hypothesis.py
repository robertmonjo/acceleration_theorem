"""Can "homogeneous" be weakened to "smooth" in the theorem?  What each hypothesis is carrying.

The base two-jet is the hinge.  A finite-time origin with an affine global clock forces linear
expansion, and linear expansion alone already gives q_base = 0.  It does not fix the jerk: a flat
Friedmann model with a proportional to t gives j = 0, while on the cone the comoving arc has j = 2
and the optical base distance D_M = r'/sqrt(g00) has j_base = k - 1.  The difference sits in the
factor sqrt(g00) of the redshift and of D_M, which exists only because the slice is a closed
round sphere carried on the cone; with the optical base it cancels from the jerk exactly at
k = 1.  So the jerk is not a consequence of smoothness plus a finite-time origin plus an affine
clock.
"""
import sympy as sp

z, d, t, to, r, nu = sp.symbols("z d t t_o r nu", positive=True)
q0, j0 = sp.symbols("q_0 j_0", real=True)

COSMOG = z - (1 + q0)/2*z**2 + (2 + 4*q0 + 3*q0**2 - j0)/6*z**3     # eq:cosmog


def read_off(series):
    """Return (q_0, j_0) by comparing a comoving distance series with the cosmographic one."""
    e = sp.expand(series - COSMOG)
    sol = sp.solve([e.coeff(z, 2), e.coeff(z, 3)], [q0, j0], dict=True)[0]
    return sp.nsimplify(sol[q0]), sp.nsimplify(sol[j0])


print("=" * 90)
print("g00. linear expansion on its own: a proportional to t, Friedmann redshift 1+z = 1/a")
print("=" * 90)
# a = t/t_o, H = 1/t, so H_0 = 1/t_o; d = int dt/a = t_o log(t_o/t) = log(1+z) in units of 1/H_0
d_lin = sp.series(sp.log(1 + z), z, 0, 4).removeO()
print(f"  d(z) = log(1+z) = {sp.expand(d_lin)}")
q, j = read_off(d_lin)
print(f"  q_base = {q},  j_base = {j}")
assert q == 0 and j == 0
print("  So q_base = 0 comes from linear expansion alone, but j_base does NOT: it comes out 0.")

print()
print("=" * 90)
print("B. the reconstruction on the cone, same linear expansion")
print("=" * 90)
d_hyp = z - z**2/2                                                  # verified in check_ubase_all_k
print(f"  d(z) = {d_hyp} + 0 z^3 + O(z^4)")
q, j = read_off(d_hyp + 0*z**3)
print(f"  q_base = {q},  j_base = {j}")
assert q == 0 and j == 2
print("  Same expansion law, same affine clock, different jerk.")
kb = sp.Symbol("k", positive=True)
q, j = read_off(z - z**2/2 + (sp.Rational(1, 2) - kb/6)*z**3)     # the optical base, eq:dmz
print(f"  optical base D_M(z) = z - z^2/2 + (1/2 - k/6) z^3:  q_base = {q},  j_base = {j}")
assert q == 0 and sp.simplify(j - (kb - 1)) == 0
print("  it coincides with the linear Friedmann value j = 0 only at k = 1.")

print()
print("=" * 90)
print("C. where the difference sits: g00 in the redshift")
print("=" * 90)
print("  Friedmann:       1 + z = t_o/t")
print("  reconstruction:  1 + z = t_o/(t sqrt(g00)),   g00(r') = 1 + 2(b-1)/k,  b = sqrt(1-k r'^2)")
k = sp.Symbol("k", positive=True)
b = sp.sqrt(1 - k*r**2)
g00 = 1 + 2*(b - 1)/k
Aser = sp.series(g00, r, 0, 5).removeO()
print(f"  g00(r') = {sp.expand(Aser)} + O(r'^6)")
print(f"  g00(0) = {g00.subs(r, 0)}   so g00 is 1 on the observer and departs at second order:")
print(f"  1/sqrt(g00) = {sp.expand(sp.series(1/sp.sqrt(g00), r, 0, 5).removeO())} + O(r'^6)")
lead = sp.simplify(sp.limit((1/sp.sqrt(g00) - 1)/r**2, r, 0))
print(f"  leading departure  {sp.nsimplify(lead)} r'^2 ,  which is nonzero for every k > 0.")
assert sp.nsimplify(lead) == sp.Rational(1, 2)
print("  g00 second-order departure in the redshift moves the third-order coefficient of d(z),")
print("  which is exactly the coefficient that carries j.  Hence j_base separates the two.")

print()
print("=" * 90)
print("D. what this means for the hypotheses")
print("=" * 90)
print("  The lapse g00 is built from b = cos gamma', the fourth ambient coordinate of a point of the")
print("  slice.  It exists because the slice is a round three-sphere carried on the cone |y| = nu t.")
print("  Roundness is what homogeneity and isotropy deliver; smoothness does not deliver it, and")
print("  without it there is no k, no gamma_k, no pole on an axis, and no zeta.")
print()
print("  Carried by 'finite-time origin' + 'affine global clock':  linear expansion, q_base = 0.")
print("  Carried by homogeneity + isotropy:  round closed slices, the cone, g00, j_base = k - 1, the")
print("  reconstruction metric, the causal endpoint k = 1, and the perspective pole.")
print()
print("  So 'smooth' suffices for no part of the second sentence of the theorem.")
