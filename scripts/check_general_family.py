"""Is `Delta = exp(alpha g(x))` the MOST GENERAL one-parameter family?

No. The most general family leaves `f` ARBITRARY. What `exp(alpha g)` adds is exactly the
leading coefficient 1/2, and that amounts to a much weaker condition.

Run:  python check_general_family.py
"""
import sympy as sp

x, gk, al = sp.symbols("x gamma_k alpha", real=True)
print(__doc__); print("=" * 78)

# ---------------------------------------------------------------- 1
print()
print("1. THE MOST GENERAL ONE-PARAMETER FAMILY")
a1 = sp.Function("a_1"); a2 = sp.Function("a_2")
print("   Delta_alpha(x) = 1 + a_1(alpha) x + a_2(alpha) x^2 + ...,  Delta_0 = 1")
print("   with F = gamma' Delta(gamma'/gamma_k):")
print("     c_1_ang = a_1(alpha)/gamma_k        c_2_ang = a_2(alpha)/gamma_k^2")
print()
print("   Eliminating alpha:  c_2_ang = a_2(a_1^{-1}(gamma_k c_1_ang))/gamma_k^2")
print()
print("""   => `f` is fixed by the PAIR (a_1, a_2), and since both are arbitrary,
      **`f` can be any function**. Given a desired `f`, it is enough to take
      a_1(alpha) = alpha and a_2(alpha) = gamma_k^2 f(alpha/gamma_k).

      So the most general family puts NO restriction on `f`, and the new proposition,
      which only asks for `f` of class C^2, already covers it.""")

# ---------------------------------------------------------------- 2
print()
print("=" * 78)
print()
print("2. WHAT `exp(alpha g)` ADDS, EXACTLY: the leading coefficient 1/2")
L1, L2 = sp.symbols("L_1 L_2", real=True)
L = L1*x + L2*x**2
D = sp.series(sp.exp(L), x, 0, 3).removeO()
A1 = sp.simplify(D.coeff(x, 1)); A2 = sp.simplify(D.coeff(x, 2))
print(f"   with  ln Delta = L_1 x + L_2 x^2:   a_1 = {A1},  a_2 = {sp.expand(A2)}")
print(f"   so  a_2 - a_1^2/2 = {sp.simplify(A2 - A1**2/2)} = L_2")
assert sp.simplify(A2 - A1**2/2 - L2) == 0
print()
print("""   This gives the exact criterion:

       leading coefficient of `f` equal to 1/2   <=>   L_2 is AFFINE in L_1

   along the family, where L_1, L_2 are the first two Taylor coefficients of
   **ln Delta**. Since the family does not distort at alpha=0, both vanish together,
   so affine here means LINEAR: L_2 = mu L_1.""")

print()
print("   Check with Delta = exp(alpha g), g = g1 x + g2 x^2/2:")
g1, g2 = sp.symbols("g_1 g_2", real=True)
Lg = sp.expand(al*(g1*x + g2*x**2/2))
print(f"     L_1 = {sp.simplify(Lg.coeff(x,1))},  L_2 = {sp.simplify(Lg.coeff(x,2))}")
print(f"     so L_2/L_1 = {sp.simplify(Lg.coeff(x,2)/Lg.coeff(x,1))} = varrho/2,  constant in alpha: LINEAR. OK")

# ---------------------------------------------------------------- 3
print()
print("=" * 78)
print()
print("3. WHAT IF `L_2` IS NOT LINEAR IN `L_1`? A counterexample")
print()
print("   Take  ln Delta = alpha x + alpha^2 x^2   (perfectly legitimate, one parameter)")
Lc = al*x + al**2*x**2
Dc = sp.series(sp.exp(Lc), x, 0, 3).removeO()
c1a = sp.simplify(Dc.coeff(x,1)/gk); c2a = sp.simplify(Dc.coeff(x,2)/gk**2)
print(f"     c_1_ang = {c1a},   c_2_ang = {sp.expand(c2a)}")
C1 = sp.Symbol("C1")
alpha_of = sp.solve(sp.Eq(c1a, C1), al)[0]
f_gen = sp.simplify(sp.expand(c2a.subs(al, alpha_of)))
print(f"     eliminating alpha:  f = {f_gen}")
print(f"     coefficient of C1^2: {sp.simplify(f_gen.coeff(C1,2))}   <-- 3/2, NOT 1/2")
assert sp.simplify(f_gen.coeff(C1,2) - sp.Rational(3,2)) == 0
print()
print("""   => with L_2 quadratic in alpha the leading coefficient is 3/2, not 1/2, and the
      whole chain of numbers changes. The 1/2 is NOT universal among one-parameter
      families: it holds only for those with L_2 linear in L_1.""")

# ---------------------------------------------------------------- 4
print()
print("=" * 78)
print("""
ANSWER

  * No: `exp(alpha g)` is not the most general form. The most general one-parameter family
    leaves `f` ARBITRARY, and the new proposition already covers it, asking only f in C^2.

  * What `exp(alpha g)` adds, no more and no less, is the leading coefficient 1/2. That
    amounts to a weaker and clearer condition:

        **the first two Taylor coefficients of `ln Delta` are proportional along the
        family**,  L_2 = mu L_1.

    Only the 2-JET of `ln Delta` enters: whatever happens at higher order in alpha or in x
    is irrelevant for `c_1` and `c_2`. In that sense `exp(alpha g)` is not a strong
    hypothesis but a way of writing that proportionality.

  * If it fails, everything downstream fails: with `ln Delta = alpha x + alpha^2 x^2` the
    leading coefficient is 3/2 and the contact point is a different one.
""")
print("ALL ASSERTIONS PASSED")
