"""Does `q_base = 0` hold for every `k`, or only at `k = 1`?

Computed from the metric for general k, with two distances: the comoving arc d(z), which has
q = 0 and j = 2, and the optical (transverse comoving) distance D_M = r'/sqrt(g00), which is the
base distance of the theorem and has q_base = 0 and j_base = k - 1. Both give q = 0 for every k.

This also checks the algebra of the conditional statement
"if q_R = q_base, then k = 1". It does not by itself justify imposing the equality.

Run:  python check_qbase_of_k.py
"""
import sympy as sp

g, k, z = sp.symbols("gamma k z", positive=True)
print(__doc__); print("=" * 78)

# work in r' (this avoids sympy's |cos|). gamma = arcsin(sqrt(k) r'), dgamma = sqrt(k) dr'/b
r = sp.Symbol("rp", positive=True)
b = sp.sqrt(1 - k*r**2)
g00 = 2*(b - 1)/k + 1
dxi_dr = sp.sqrt(1 - (1-b)**2/k)/(b*g00)
dg_dr  = sp.sqrt(k)/b

N = 7
sx = sp.series(dxi_dr, r, 0, N).removeO()
sg = sp.series(dg_dr,  r, 0, N).removeO()
print()
print("1. SERIES IN r'")
print("   dxi/dr'    =", sp.expand(sx))
print("   dgamma/dr' =", sp.expand(sg))
xi_r = sp.integrate(sp.expand(sx), r)
g_r  = sp.integrate(sp.expand(sg), r)
print("   xi(r')     =", sp.expand(xi_r))
print("   gamma(r')  =", sp.expand(g_r))

# invert gamma(r') to get r'(gamma), and compose xi
G = sp.Symbol("G", positive=True)
c = sp.symbols("c1:6")
rG = sum(c[i]*G**(i+1) for i in range(5))
res = sp.expand(sp.series(g_r.subs(r, rG) - G, G, 0, 6).removeO())
solc = sp.solve([res.coeff(G, m) for m in range(1, 6)], list(c), dict=True)[0]
rG = sp.simplify(rG.subs(solc))
xi_g = sp.expand(sp.series(xi_r.subs(r, rG), G, 0, 6).removeO())
print()
print("2. xi(gamma) =", sp.simplify(xi_g))
c0 = sp.simplify(xi_g.coeff(G, 1))
print(f"   linear coefficient c0 = {c0}")
xi = xi_g
g = G

# normalisation: u_base = gamma / c0, so that u = z + O(z^2)
u_sym = sp.Symbol("u", positive=True)
xi_of_u = sp.simplify(xi.subs(g, u_sym/c0))
print()
print("2. NORMALISATION: u = gamma/c0, so that u = z + O(z^2)")
print("   xi(u) =", sp.simplify(sp.expand(sp.series(xi_of_u, u_sym, 0, 5).removeO())))

# invert: u(z) with xi = ln(1+z)
X = sp.Symbol("X")                      # X = xi = ln(1+z)
sx = sp.expand(sp.series(xi_of_u, u_sym, 0, 5).removeO())
a2, a3 = sp.symbols("a2 a3")
uX = X + a2*X**2 + a3*X**3
resid = sp.expand(sp.series(sx.subs(u_sym, uX) - X, X, 0, 4).removeO())
sol = sp.solve([resid.coeff(X, 2), resid.coeff(X, 3)], [a2, a3], dict=True)[0]
uX = sp.simplify(X + sol[a2]*X**2 + sol[a3]*X**3)
print()
print("3. u(xi) =", sp.expand(uX))
uz = sp.expand(sp.series(uX.subs(X, sp.log(1+z)), z, 0, 4).removeO())
print("   u(z)   =", sp.simplify(uz))

q0, j0 = sp.symbols("q_0 j_0")
ref = z - (1+q0)/2*z**2 - (j0 - 3*q0**2 - 4*q0 - 2)/6*z**3
sysol = sp.solve([sp.Eq(uz.coeff(z,2), ref.coeff(z,2)),
                  sp.Eq(uz.coeff(z,3), ref.coeff(z,3))], [q0, j0], dict=True)[0]
qb = sp.simplify(sysol[q0]); jb = sp.simplify(sysol[j0])
print()
print("4. THE ARC d(z), FOR GENERAL `k`")
print(f"   q(k) = {qb}")
print(f"   j(k) = {jb}")
assert qb == 0 and jb == 2

# the optical base: D_M = r'/sqrt(g00), with r'(gamma) from the inversion of part 2 and gamma = sqrt(k) u
DM_u = sp.expand(sp.series((rG/sp.sqrt(2*(sp.sqrt(1 - k*rG**2) - 1)/k + 1)).subs(G, sp.sqrt(k)*u_sym),
                           u_sym, 0, 4).removeO())
DMz = sp.expand(sp.series(DM_u.subs(u_sym, uz), z, 0, 4).removeO())
solM = sp.solve([sp.Eq(DMz.coeff(z, 2), ref.coeff(z, 2)),
                 sp.Eq(DMz.coeff(z, 3), ref.coeff(z, 3))], [q0, j0], dict=True)[0]
qM = sp.simplify(solM[q0]); jM = sp.simplify(solM[j0])
print("   the optical base D_M = r'/sqrt(g00):")
print(f"   D_M(z)    = {DMz}")
print(f"   q_base(k) = {qM}")
print(f"   j_base(k) = {jM}")
assert qM == 0 and sp.simplify(jM - (k - 1)) == 0
qb, jb = qM, jM
print()
print(f"   {'k':>7} {'q_base':>12} {'j_base':>12} {'q_R = 1-k':>12}")
print("   " + "-" * 48)
for kv in [1, sp.Rational(6,5), sp.Rational(3,2), 2, 3]:
    print(f"   {float(kv):>7.3f} {float(qb.subs(k,kv)):>12.6f} {float(jb.subs(k,kv)):>12.6f}"
          f" {float(1-kv):>12.6f}")

print()
print("=" * 78)
assert sp.simplify(qb) == 0
assert sp.solve(sp.Eq(qb, 1 - k), k) == [1]          # q_R = 1 - k equals q_base only at k = 1
if sp.simplify(qb) == 0:
    print("   q_base = 0 for EVERY k.")
    print("   Imposing q_R = q_base, the conditional selector gives k=1;")
    print("   this script does not derive the physical necessity of that equality.")
else:
    print("   q_base DEPENDS on k  =>  the comparison must be redone against q_base(k), not 0.")
    eq = sp.simplify(qb - (1 - k))
    print(f"   q_R - q_base = {sp.simplify((1-k) - qb)}")
    sols = sp.solve(sp.Eq(qb, 1-k), k)
    print(f"   q_R = q_base  <=>  k = {sols}")
print()
print("ALL CHECKS PASSED.")
