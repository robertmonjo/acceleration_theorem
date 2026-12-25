"""The hypothesis is a 2-jet statement, not a functional identity.

The theorem never uses more of the class than (c_1, c_2).  So instead of asking the class to be
a one-parameter group, ask only what the second-order expansion needs.  Write

    log Delta(gamma') = L_1 gamma' + L_2 gamma'^2 + L_3 gamma'^3 + ...      (cumulants)
    Delta(gamma')     = 1 + c_1 gamma' + c_2 gamma'^2 + ...                 (moments)

so c_1 = L_1 and c_2 = L_2 + L_1^2/2 identically.  The claim tested here:

    HYPOTHESIS (weak)   L_2 is an AFFINE function of L_1 along the class,  L_2 = (varrho/2) L_1 + w
    <=>                 c_2 = (1/2) c_1^2 + (varrho/2) c_1 + w

an equivalence, not just an implication.  The leading 1/2 is then forced by the moment-to-cumulant
conversion alone, and the group law (which additionally demands w = 0 and linearity in a chosen
parameter) is strictly stronger than needed.

Consequences checked below: the PRD 2018 envelope variant, which is NOT a group (see
check_envelope_not_group.py), satisfies the weak hypothesis exactly, with w = w_3.
"""
import sympy as sp

g, gk, a, l, w = sp.symbols("gamma gamma_k alpha lambda w", positive=True)
w3 = sp.Symbol("w_3", real=True)

print("=" * 88)
print("A. the equivalence, with no class and no parameter")
print("=" * 88)
L1, L2 = sp.symbols("L_1 L_2", real=True)
c1e = L1
c2e = L2 + L1**2/2
print(f"  c_1 = L_1,   c_2 = L_2 + L_1^2/2   (identically)")
# forward: L_2 = l L_1 + w  =>  c_2 = c_1^2/2 + l c_1 + w
fwd = sp.simplify(c2e.subs(L2, l*L1 + w) - (c1e**2/2 + l*c1e + w))
print(f"  L_2 = lambda L_1 + w   =>   c_2 - [c_1^2/2 + lambda c_1 + w] = {fwd}")
# backward: c_2 = c_1^2/2 + l c_1 + w  =>  L_2 = l L_1 + w
bwd = sp.simplify((c1e**2/2 + l*c1e + w) - c1e**2/2 - (l*L1 + w))
print(f"  c_2 = c_1^2/2 + lambda c_1 + w   =>   L_2 - [lambda L_1 + w] = {bwd}")
assert fwd == 0 and bwd == 0
print("  => EQUIVALENT.  The 1/2 is the moment-to-cumulant conversion and nothing else;")
print("     no group, no exponential form, no functional equation is needed for it.")

print()
print("=" * 88)
print("B. the PRD 2018 maps, both of them, in cumulant coordinates")
print("=" * 88)
x = g/gk
Din = (1 - x)**(-a)

def cumulants(F, name, order=4):
    R = sp.simplify(F/g)
    ser = sp.series(sp.log(R), g, 0, order).removeO()
    L = [sp.simplify(sp.expand(ser.coeff(g, n))) for n in range(1, order)]
    print(f"\n  {name}")
    for n, Ln in enumerate(L, start=1):
        print(f"     L_{n} = {Ln}")
    return L

La = cumulants(g*Din, "(a)  F = gamma' Delta^alpha")
print(f"     L_2 - L_1/(2 gamma_k) = {sp.simplify(La[1] - La[0]/(2*gk))}   <- affine, intercept 0")
assert sp.simplify(La[0] - a/gk) == 0 and sp.simplify(La[1] - La[0]/(2*gk)) == 0

Wb = lambda uu: uu + w3*uu**3
Lb = cumulants(Wb(g*Din), "(b)  F = W(gamma' Delta^alpha),  W(u) = u + w_3 u^3")
print(f"     L_2 - L_1/(2 gamma_k) = {sp.simplify(Lb[1] - La[0]/(2*gk))}   <- affine, intercept w_3")
assert sp.simplify(Lb[0] - La[0]) == 0 and sp.simplify(Lb[1] - La[0]/(2*gk) - w3) == 0

print()
print("  So variant (b) FAILS the group law and SATISFIES the weak hypothesis, with")
print("  varrho = 1 and w = w_3.  The arctan envelope of the PRD 2018 is w_3 = -1/12:")
print(f"     2 arctan(u/2) = {sp.series(2*sp.atan(g/2), g, 0, 5)}")
assert sp.series(2*sp.atan(g/2), g, 0, 5).removeO().coeff(g, 3) == sp.Rational(-1, 12)

print()
print("=" * 88)
print("C. and the structure is genuinely 2-jet: it breaks at third order")
print("=" * 88)
L3a, L3b = sp.simplify(La[2]), sp.simplify(Lb[2])
print(f"  L_3 without envelope = {L3a}")
print(f"  L_3 with envelope    = {sp.expand(L3b)}")
print(f"  difference           = {sp.simplify(sp.expand(L3b - L3a))}")
diff = sp.simplify(sp.expand(L3b - L3a))
print(f"  does it depend on alpha? {'YES' if a in diff.free_symbols else 'no'}")
assert sp.simplify(diff - 2*a*w3/gk) == 0 and a in diff.free_symbols
print("  => the envelope's contribution is alpha-independent at second order and alpha-dependent")
print("     at third.  The affine structure is exactly a 2-jet property, which is exactly the")
print("     order the theorem uses.  Asking for it as a functional identity was overreach.")

print()
print("=" * 88)
print("D. what each hypothesis costs")
print("=" * 88)
rows = [
    ("Delta_alpha = exp(alpha g), group law", "L_1, L_2 linear in alpha, both intercepts 0",
     "excludes every envelope"),
    ("L_1, L_2 affine in a parameter", "reparametrisation-dependent", "harmless but not invariant"),
    ("L_2 affine in L_1  [the one to use]", "c_2 = c_1^2/2 + (varrho/2) c_1 + w", "PRD 2018 (a) and (b) both pass"),
]
print(f"  {'hypothesis':<40}{'says':<46}{'cost'}")
for h, s_, c in rows:
    print(f"  {h:<40}{s_:<46}{c}")
print("\n  The third is invariant under reparametrisation of the class, is implied by the first,")
print("  and is all the tangency proposition ever uses.")
print()
print("ALL CHECKS PASSED.")
