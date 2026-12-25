"""Every step of the jet lemma, so its proof can show the algebra instead of pointing at it.

The comparator series of Eq. (cosmog) is

    d(z) = z - (1+q_0)/2 z^2 + (2 + 4q_0 + 3q_0^2 - j_0)/6 z^3 + O(z^4) ,

so a two-jet (q,j) is the same thing as the pair of coefficients (B_2, B_3) of that series.  The
lemma composes the identification F(d) = d + c_1 d^2 + c_2 d^3 + ... with the base series and reads
the new pair off.  This script carries out the composition, inverts the dictionary, and checks the
two identities of Eq. (jetgeneral) as well as the specialisation to the optical base,
q_base = 0, j_base = k - 1.
"""
import sympy as sp

z, c1, c2 = sp.symbols("z c_1 c_2", real=True)
qb, jb, qa, ja = sp.symbols("q_base j_base q_app j_app", real=True)


def series_of(q, j):
    """the comparator series, Eq. (cosmog), as a polynomial in z through z^3"""
    return z - (1 + q)/2*z**2 + (2 + 4*q + 3*q**2 - j)/6*z**3


print("=" * 94)
print("A. the dictionary between a two-jet and two coefficients")
print("=" * 94)
d_base = series_of(qb, jb)
print(f"  d(z) = {sp.expand(d_base)}")
B2, B3 = d_base.coeff(z, 2), d_base.coeff(z, 3)
print(f"    B_2 = {B2}")
print(f"    B_3 = {sp.expand(B3)}")
inv = sp.solve([sp.Eq(B2, sp.Symbol("b_2")), sp.Eq(B3, sp.Symbol("b_3"))], [qb, jb], dict=True)[0]
print(f"  inverting:  q = {sp.simplify(inv[qb])},   j = {sp.simplify(inv[jb])}")

print()
print("=" * 94)
print("B. composing the identification with the base series")
print("=" * 94)
F = lambda u: u + c1*u**2 + c2*u**3
d_app = sp.expand(sp.series(F(d_base), z, 0, 4).removeO())
A2, A3 = sp.expand(d_app.coeff(z, 2)), sp.expand(d_app.coeff(z, 3))
print(f"  d_app(z) = F(d_base(z)) = z + ({A2}) z^2 + (...) z^3 + O(z^4)")
print(f"    coefficient of z^2 : {sp.simplify(A2)}")
print(f"    coefficient of z^3 : {sp.simplify(A3)}")
print()
print(f"  A_2 - B_2 = {sp.simplify(A2 - B2)}   <- the identification shifts it by c_1 alone")
assert sp.simplify(A2 - B2 - c1) == 0

print()
print("=" * 94)
print("C. reading the new two-jet off, which is Eq. (jetgeneral)")
print("=" * 94)
sol = sp.solve([sp.Eq(series_of(qa, ja).coeff(z, 2), A2),
                sp.Eq(series_of(qa, ja).coeff(z, 3), A3)], [qa, ja], dict=True)[0]
q_app = sp.simplify(sp.expand(sol[qa]))
j_app = sp.simplify(sp.expand(sol[ja]))
print(f"  q_app = {q_app}")
print(f"  j_app = {sp.expand(j_app)}")
assert sp.simplify(q_app - (qb - 2*c1)) == 0
assert sp.simplify(j_app - (jb - 2*c1 - 6*c1*qb + 12*c1**2 - 6*c2)) == 0
print()
print("  both match Eq. (jetgeneral). q_app is affine in q_base with no cross term in")
print("  c_1, so a departure from homogeneity adds to the inferred deceleration and cannot")
print("  amplify or cancel the contribution of the identification.")

print()
print("=" * 94)
print("D. the specialisation to the optical base, q_base = 0 and j_base = k - 1")
print("=" * 94)
kk = sp.Symbol("k", positive=True)
qe = sp.simplify(q_app.subs({qb: 0, jb: kk - 1}))
je = sp.simplify(j_app.subs({qb: 0, jb: kk - 1}))
print(f"  q_app = {qe}")
print(f"  j_app = {sp.expand(je)}")
assert sp.simplify(qe + 2*c1) == 0
assert sp.simplify(je - (kk - 1 - 2*c1 + 12*c1**2 - 6*c2)) == 0
print()
q0, j0 = sp.symbols("q_0 j_0", real=True)
back = sp.solve([sp.Eq(qe, q0), sp.Eq(je, j0)], [c1, c2], dict=True)[0]
print(f"  inverting:  c_1 = {sp.simplify(back[c1])},   c_2 = {sp.simplify(sp.expand(back[c2]))}")
assert sp.simplify(back[c1] + q0/2) == 0
assert sp.simplify(back[c2] - (kk - 1 - 2*back[c1] + 12*back[c1]**2 - j0)/6) == 0
print("  so the jet is fixed by the observed pair, not free.")
