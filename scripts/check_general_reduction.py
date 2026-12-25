"""The one-parameter reduction WITHOUT choosing a family: a generic c_2 = f(c_1).

The question is how much of the one-parameter argument survives when no family is picked
and the reduction is left as an arbitrary C^2 function c_2 = f(c_1).

Run:  python check_general_reduction.py
"""
import sympy as sp

c1 = sp.Symbol("c_1", real=True)
f = sp.Function("f")
print(__doc__); print("=" * 78)

k_ = sp.Symbol("k", positive=True)
# eq:locus and eq:attributed, optical base (j_base = k - 1)
ell = 2*c1**2 - c1/3 + (k_ - 2)/6
Oa = sp.expand(6*c1**2 - c1 + (k_ - 2)/2 - 3*f(c1))

print()
print("1. THE ATTRIBUTED RADIATION, FOR AN ARBITRARY `f`")
print(f"   Omega_r^attr(c_1) = {Oa}")
print(f"   and Omega_r^attr >= 0  <=>  f(c_1) <= l(c_1)  with  l(c_1) = {ell}")
sol = sp.solve(sp.Eq(Oa, 0), f(c1))[0]
assert sp.simplify(sol - ell) == 0
print("   (checked: Omega_r^attr = 0  <=>  f = l)")

print()
print("=" * 78)
print()
print("2. THE TWO CONDITIONS, IN GENERAL")
d1 = sp.diff(Oa, c1)
print(f"   d/dc_1 Omega_r^attr = {sp.simplify(d1)}")
print("   At an interior contact point the vanishing is a MINIMUM, so the derivative is zero:")
cond = sp.solve(sp.Eq(d1, 0), sp.Derivative(f(c1), c1))[0]
print(f"     f'(c_1*) = {sp.simplify(cond)}")
print(f"   and the derivative of the locus is  l'(c_1) = {sp.diff(ell, c1)}")
assert sp.simplify(cond - sp.diff(ell, c1)) == 0
print("   THEY ARE THE SAME: f'(c_1*) = l'(c_1*).")
print()
print("   So the two conditions read, with no family involved:")
print("     (a)  f(c_1*) = l(c_1*)        contact")
print("     (b)  f'(c_1*) = l'(c_1*)      TANGENCY")
print()
d2 = sp.simplify(sp.diff(Oa, c1, 2))
print(f"   and for a MINIMUM rather than a maximum:  d2/dc_1^2 Omega_r^attr = {d2} >= 0, i.e.")
print(f"     (c)  f''(c_1*) <= l'' = {sp.diff(ell, c1, 2)}")

print()
print("=" * 78)
print("""
3. THE GENERAL THEOREM

   Let the reduction be `c_2 = f(c_1)` with `f` of class C^2. If the comparator attributes
   no negative radiation over the class, and attributes zero at an interior point `c_1*`, then

       f(c_1*) = l(c_1*),     f'(c_1*) = l'(c_1*) = 4c_1* - 1/3,     f''(c_1*) <= 4

   That is: **the graph of `f` is TANGENT to the locus**, touching it from below. No family,
   no coefficient 1/2, no `B`.

   Proof: a differentiable function touching a differentiable barrier from below has the same
   derivative there, and its second derivative cannot exceed that of the barrier. One line.

   The POINT `c_1*` is NOT determined in general: it comes from solving `f' = l'`, which
   depends on `f`. **Here, and only here, does the family enter.**
""")

print("=" * 78)
print()
print("4. WHAT EACH `f` GIVES")
lam, kk = sp.symbols("lambda k", positive=True)
gk = sp.acos(1 - kk/2)
fq = c1**2/2 + lam*c1 + sp.Symbol("c")
cstar = sp.solve(sp.Eq(sp.diff(fq, c1), sp.diff(ell, c1)), c1)[0]
print(f"   f quadratic with leading coefficient 1/2:  c_1* = {sp.simplify(cstar)} = lambda/3 + 1/9")
print(f"     f'' = 1 <= 4: contact from below, as required.")
print()
print(f"   {'lambda':>26} {'c_1*':>26} {'at k=1':>10}")
print("   " + "-" * 66)
for nom, lv in [("power  sqrt(k)/(2 gamma_k)", sp.sqrt(kk)/(2*gk)),
                ("exponential  sqrt(k)/gamma_k", sp.sqrt(kk)/gk)]:
    cs = sp.simplify(cstar.subs(lam, lv))
    print(f"   {nom:>26} {str(sp.simplify(cs)):>26} {float(cs.subs(kk,1)):>10.6f}")
B = 2 + 3*sp.sqrt(kk)/gk
assert sp.simplify(cstar.subs(lam, sp.sqrt(kk)/(2*gk)) - B/18) == 0
assert not cstar.has(k_)            # the contact point does not depend on the base jerk
print()
print("   the first is B/18: the published figure belongs to the POWER family.")
print()
print("   an `f` with f'' > 4 is excluded: it would cross the locus instead of touching it.")
print()
print("ALL ASSERTS PASSED")
