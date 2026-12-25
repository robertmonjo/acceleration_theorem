"""How much irregularity the conclusion tolerates.

The jet lemma is stated on the homogeneous base, the optical distance D_M, where q_base = 0 and
j_base = k - 1.  Here the same
composition is carried out with a general base two-jet, which is what an approximately homogeneous
slice supplies.  The relation between the inferred and the base deceleration turns out to be affine
and exact,

    q_app = q_base - 2 c_1 ,

so a deviation from homogeneity enters the conclusion additively and at first order, with no
cross term.  Combined with the lower bound c_1 >= s/2 of check_zeta_domain.py, this gives a
quantitative tolerance: apparent acceleration survives every irregularity with |q_base| < s.
"""
import sympy as sp

z, c1, c2, s = sp.symbols("z c_1 c_2 s", real=True)
qb, jb, qa, ja = sp.symbols("q_base j_base q_app j_app", real=True)


def cosmog(q, j):
    """The comoving distance series of a comparator with deceleration q and jerk j."""
    return z - (1 + q)/2*z**2 + (2 + 4*q + 3*q**2 - j)/6*z**3


print("=" * 90)
print("A. the jet lemma on a general base")
print("=" * 90)
base = cosmog(qb, jb)
p = base + c1*base**2 + c2*base**3                        # the radial identification applied to it
d_app = sp.expand(sp.series(p, z, 0, 4).removeO())
target = cosmog(qa, ja)
sol = sp.solve([sp.expand(d_app - target).coeff(z, 2),
                sp.expand(d_app - target).coeff(z, 3)], [qa, ja], dict=True)[0]
q_gen = sp.simplify(sp.expand(sol[qa]))
j_gen = sp.simplify(sp.expand(sol[ja]))
print(f"  q_app = {q_gen}")
print(f"  j_app = {sp.collect(j_gen, c1)}")
assert sp.simplify(q_gen - (qb - 2*c1)) == 0, "q_app is not q_base - 2 c_1"
print()
print("  The first relation is exact and affine: the base deceleration enters additively, with no")
print("  cross term in c_1, so an irregularity cannot amplify or cancel the identification's part.")

print()
print("=" * 90)
print("B. the homogeneous case is recovered")
print("=" * 90)
k = sp.Symbol("k", positive=True)
sub = {qb: 0, jb: k - 1}
print(f"  at q_base = 0, j_base = k - 1:   q_app = {sp.simplify(q_gen.subs(sub))},"
      f"   j_app = {sp.expand(j_gen.subs(sub))}")
assert sp.simplify(q_gen.subs(sub) + 2*c1) == 0
assert sp.expand(j_gen.subs(sub) - (k - 1 - 2*c1 + 12*c1**2 - 6*c2)) == 0
print("  which are the two displayed relations of the jet lemma.")

print()
print("=" * 90)
print("C. the tolerance")
print("=" * 90)
print("  A perspective identification has c_1 = s/(1+zeta) with zeta in (-1,1], hence c_1 >= s/2.")
print("  Writing delta for the base deceleration left by the irregularity,")
print("      q_app = delta - 2 c_1 <= delta - s ,")
print("  so q_app < 0 for every irregularity with delta < s.  The conclusion has a margin.")
print()
print(f"  {'s':>6} | {'c_1 (stereographic)':>20} | {'q_app at delta=0':>17} | {'largest delta':>14}")
for sv in [sp.Rational(1, 10), sp.Rational(1, 2), 1, 2]:
    c1v = sv/2
    print(f"  {float(sv):>6.2f} | {float(c1v):>20.4f} | {float(-2*c1v):>17.4f} | {float(sv):>14.4f}")
for sv in [sp.Rational(1, 10), 1, 2]:
    for delta in [sv/2, sv*sp.Rational(9, 10)]:
        assert (delta - 2*(sv/2)) < 0, "the margin claim fails"
print()
print("  Equality is the stereographic pole, which is the least favourable admissible case, so the")
print("  margin quoted is the worst case over the whole admissible range of poles.")

print()
print("=" * 90)
print("D. what is NOT stable")
print("=" * 90)
print("  j_app carries j_base linearly as well, and j_base = k - 1 is a property of the exact")
print("  hyperspherical slice (check_smooth_hypothesis.py).  So the jerk")
print("  is a statement about the geometry and degrades with the irregularity, whereas the sign of")
print("  q_app does not, as long as the irregularity stays below s.")
coeff_jb = sp.simplify(sp.diff(j_gen, jb))
print(f"  d j_app / d j_base = {coeff_jb}")
assert coeff_jb == 1
print("  The selection k = 1 and the value of varrho are likewise not covered by this proposition.")
print()
print("ALL CHECKS PASSED.")
