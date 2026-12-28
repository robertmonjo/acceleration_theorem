"""One family for every projection the programme has used, and what varrho turns out to be.

Four papers use six different radial identifications.  Written as a projection factor Delta in the
comoving angle, all of them have the same shape: a pole of some order at some angle, multiplied by
a factor that is regular and even at the observer,

    log Delta = -alpha log(1 - gamma/gamma_0) + (even regular part) .

This script computes the cumulants of each published factor, reads off varrho = 2 L_2 / L_1, and
checks the rule that follows: for a factor whose only singularity is that pole and whose regular
part is trivial,

    varrho = gamma_k / gamma_0 ,

so varrho is the ratio of the edge of the chart to the angle of the pole, and varrho = 1 says the
pole sits on the edge.  The published maps read t/t0 as 1/(1+z), as Monjo & Campoamor-Stursberg
(2023) do, with log(1+z) = r' + r'^3/2 at k = 1; in that reading the perspective factor obeys the
same rule with 1 + zeta in the role of gamma_0.  With t/t0 taken on the past cone of g instead,
log(t/t0) = -gamma + gamma^2/2 - ..., the quadratic term changes varrho (check_cone_cumulants.py).

Everything is at k = 1, where gamma_k = pi/3.
"""
import sympy as sp

g = sp.Symbol("gamma", positive=True)
ze = sp.Symbol("zeta", real=True)
gk = sp.pi/3

# t/t0 read as 1/(1+z), the convention of the published maps; at k = 1, r' = sin gamma',
# log(1+z) = r' + r'^3/2 + ...  (not log(t0/t) along the cone of g, which has a gamma^2 term)
rp = sp.sin(g)
t_cone = sp.exp(-(rp + rp**3/2))


def cumulants(Delta):
    """L_1 and L_2 of log Delta in the normalised angle ghat = gamma/gamma_k"""
    L = sp.expand(sp.series(sp.log(Delta), g, 0, 3).removeO())
    return sp.simplify(L.coeff(g, 1)*gk), sp.simplify(L.coeff(g, 2)*gk**2)


MAPS = [
    ("PRD2017 f0      sin(g)/g",            sp.sin(g)/g),
    ("PRD2017 f1      (1-g/pi)^-1",         1/(1 - g/sp.pi)),
    ("PRD2017 f2      (1-g/(pi/2))^-1/2",   1/sp.sqrt(1 - g/(sp.pi/2))),
    ("PRD2018         (1-ghat)^-1",         1/(1 - g/gk)),
    ("CQG2023 global  (2-cos g)/(1-g/2)",   (2 - sp.cos(g))/(1 - g/2)),
    ("CQG2023 local   perspective zeta=1",  2/(t_cone*sp.cos(g) + 1)),
]

print("=" * 96)
print("A. the shape parameter of every published projection factor, at k = 1")
print("=" * 96)
print(f"  {'map':<38} {'varrho':>14} {'pole angle gamma_0':>22}")
for name, D in MAPS:
    L1, L2 = cumulants(D)
    if L1 == 0:
        print(f"  {name:<38} {'undefined':>14} {'none, c_1 = 0':>22}")
        continue
    rho = sp.simplify(2*L2/L1)
    print(f"  {name:<38} {str(sp.nsimplify(rho)):>14} {float(gk/rho):>22.4f}")

print()
print("=" * 96)
print("B. the rule, for a pure pole of order alpha at gamma_0")
print("=" * 96)
al, g0 = sp.symbols("alpha gamma_0", positive=True)
L1, L2 = cumulants((1 - g/g0)**(-al))
rho_pure = sp.simplify(2*L2/L1)
print(f"  Delta = (1 - gamma/gamma_0)^(-alpha):  L_1 = {L1},  varrho = {rho_pure}")
assert sp.simplify(rho_pure - gk/g0) == 0
print("  so varrho = gamma_k/gamma_0, independent of alpha: the order of the pole sets L_1,")
print("  the position of the pole sets varrho.")
assert sp.simplify(sp.solve(sp.Eq(rho_pure, 1), g0)[0] - gk) == 0
print("  varrho = 1  <=>  gamma_0 = gamma_k : the pole sits on the edge of the chart.")

print()
print("=" * 96)
print("C. with t/t0 = 1/(1+z), the perspective factor obeys the rule with 1 + zeta as the pole angle")
print("=" * 96)
L1p, L2p = cumulants((1 + ze)/(t_cone*sp.cos(g) + ze))
rho_p = sp.simplify(2*L2p/L1p)
print(f"  varrho(zeta) = {sp.nsimplify(rho_p)}")
assert sp.simplify(gk/rho_p - (1 + ze)) == 0
z_star = sp.solve(sp.Eq(rho_p, 1), ze)[0]
print(f"  varrho = 1 at zeta = {sp.nsimplify(z_star)} = {float(z_star):.6f}")
assert sp.simplify(z_star - (gk - 1)) == 0

print()
print("=" * 96)
print("D. an even regular prefactor moves varrho without touching L_1")
print("=" * 96)
L1a, L2a = cumulants(1/(1 - g/2))
L1b, L2b = cumulants((2 - sp.cos(g))/(1 - g/2))
print(f"  pole alone   (1-g/2)^-1        : L_1 = {L1a}, varrho = {sp.nsimplify(2*L2a/L1a)}")
print(f"  with (2-cos g)                 : L_1 = {L1b}, varrho = {sp.nsimplify(2*L2b/L1b)}")
assert sp.simplify(L1a - L1b) == 0
print("  same L_1, different varrho: log(2-cos g) = g^2/2 + ... is even, so it feeds L_2 only.")

print()
print("=" * 96)
print("E. the local scheme of the CQG 2023 is not at its own contact point")
print("=" * 96)
c1 = sp.Symbol("c_1")
rho_loc = sp.pi/6                                   # its varrho with t/t0 = 1/(1+z), from part A
c1_loc = sp.Rational(1, 4)                          # alpha/(1+zeta) with alpha = 1/2, zeta = 1
print(f"  c_1 = alpha/(1+zeta) = {c1_loc}, which is the value Table tab:varrho lists")
print(f"  its own varrho = {sp.nsimplify(rho_loc)} = {float(rho_loc):.4f}, not the 0.8727 of Table tab:varrho,")
print("  that number being the varrho the contact condition would require to give Omega_m = 1/3.")
c1star = sp.Rational(1, 9) + rho_loc/(6*gk)
print(f"  contact point of its own class: c_1* = {sp.nsimplify(c1star)} = {float(c1star):.4f}")
assert sp.simplify(c1star - sp.Rational(7, 36)) == 0
locus = 2*c1**2 - c1/3 + sp.Rational(1, 6)        # comoving arc as base (j = 2)
locus_opt = locus - sp.Rational(1, 3)               # optical base at k = 1 (j_base = 0)
f = c1**2/2 + rho_loc*c1/(2*gk)                     # w_3 = 0, no envelope
Om_r = sp.simplify(3*(locus - f))
val = sp.simplify(Om_r.subs(c1, c1_loc))
print(f"  attributed radiation at c_1 = 1/4 : Omega_r = {sp.nsimplify(val)} = {float(val):.4f}")
assert sp.simplify(val - sp.Rational(11, 32)) == 0
print("  with the comoving arc as base.")
val_opt = sp.simplify(3*(locus_opt - f).subs(c1, c1_loc))
print(f"  with the optical base of the theorem the locus is lower by 1/3: Omega_r = {sp.nsimplify(val_opt)}")
assert sp.simplify(val_opt - (val - 1)) == 0
