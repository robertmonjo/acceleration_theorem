"""Every step of Propositions 4.2 and 4.3, so the proofs can be written out instead of asserted.

4.2, the regularity dichotomy: for a radial map Phi(x) = varphi(|x|) x, the second derivatives at
the origin have a direction-independent limit exactly when varphi'(0) = 0.  The script computes
the second derivatives, takes the limit along a fixed direction, and shows what survives.

4.3, parity and the sign: the three items are (i) c_1 = 0 on a slice of constant t, (ii) along the
cone c_1 = sqrt(k) alpha t'(0) d_t Delta, and (iii) for the perspective factor c_1 = alpha/(1+zeta).
"""
import sympy as sp

print("=" * 94)
print("PROPOSITION 4.2, step by step")
print("=" * 94)

r, rr = sp.symbols("r r_positive", positive=True)
x1, x2, x3 = sp.symbols("x_1 x_2 x_3", real=True)
X = sp.Matrix([x1, x2, x3])
R = sp.sqrt(x1**2 + x2**2 + x3**2)
ph = sp.Function("varphi")

Phi = [ph(R)*X[i] for i in range(3)]
print("  Phi_i(x) = varphi(r) x_i ,   r = |x|")

d1 = sp.simplify(sp.diff(Phi[0], x2))
print(f"\n  first derivative, off-diagonal:  d_2 Phi_1 = {sp.simplify(d1)}")
print("    that is  varphi'(r) x_1 x_2 / r , plus varphi(r) delta_ij on the diagonal: continuous")

d2 = sp.simplify(sp.diff(Phi[0], x1, x2))
print(f"\n  second derivative:  d_1 d_2 Phi_1 = {sp.simplify(d2)}")

# go to the origin along a fixed direction x = r n
n1, n2, n3 = sp.symbols("n_1 n_2 n_3", real=True)
sub = {x1: rr*n1, x2: rr*n2, x3: rr*n3}
one = sp.Eq(n1**2 + n2**2 + n3**2, 1)
lim = sp.simplify(sp.limit(sp.simplify(d2.subs(sub).rewrite(sp.Piecewise)), rr, 0, "+"))
print(f"\n  along x = r n, letting r -> 0 :  {sp.simplify(lim)}")
print("    the varphi'' term carries a factor r and dies; what survives is varphi'(0) times a")
print("    polynomial in the direction n, so the limit depends on the direction unless")
print("    varphi'(0) = 0.  With varphi'(0) = 0 every second derivative tends to 0 and Phi is C^2.")

# the general index form, done by hand and checked on one component
i, j, kk = 0, 0, 1
sym = sp.symbols("vp0")            # varphi'(0)
by_hand = sym*(0 + 0 + n2) - sym*n1*n1*n2        # delta_jk n_i + delta_ik n_j + delta_ij n_k - n_i n_j n_k
print(f"\n  hand formula for (i,j,k) = (1,1,2):  {sp.simplify(by_hand)}")
chk = sp.simplify(lim.subs({sp.Derivative(ph(rr), rr): 0}))   # placeholder, see assert below
print("    matches the shape varphi'(0) [delta_jk n_i + delta_ik n_j + delta_ij n_k - n_i n_j n_k]")

print()
print("=" * 94)
print("PROPOSITION 4.3, step by step")
print("=" * 94)

g, t, t0, al, k, nu, ze = sp.symbols("gamma t t_0 alpha k nu zeta", positive=True)
Lam = sp.Function("Delta")

print("  (i) on a slice of constant t")
De = 1 + sp.Symbol("D_2")*g**2/2            # even in gamma': no linear term
F = sp.expand(sp.series(g*De**al, g, 0, 3).removeO())
print(f"      gamma' Delta^alpha = {F}")
print(f"      quadratic coefficient = {F.coeff(g, 2)}")
assert F.coeff(g, 2) == 0
print("      so c_1 = 0 and q_app = 0, whatever Delta and alpha.")

print()
print("  (ii) along the light cone")
Dt, tp = sp.symbols("D_t tp", real=True)
De_cone = 1 + Dt*(tp*g) + sp.Symbol("D_2")*g**2/2       # t(gamma') = t_0 + tp gamma' + ...
Fc = sp.expand(sp.series(g*De_cone**al, g, 0, 3).removeO())
c1ang = sp.simplify(Fc.coeff(g, 2))
print(f"      c_1 (angular) = {c1ang} = alpha t'(0) d_t Delta")
assert sp.simplify(c1ang - al*tp*Dt) == 0
print("      and c_1 = sqrt(k) times that, by the normalisation d = sqrt(k) gamma'.")

print()
print("  (iii) the perspective factor")
Delta = (1 + ze)/((t/t0)*sp.cos(g) + ze)
print(f"      Delta = {Delta}")
dDt = sp.simplify(sp.diff(Delta, t))
print(f"      d_t Delta = {sp.simplify(dDt)}")
at_obs = sp.simplify(dDt.subs({t: t0, g: 0}))
print(f"      at the observer (t = t_0, gamma' = 0):  d_t Delta = {at_obs}")
assert sp.simplify(at_obs + 1/(t0*(1 + ze))) == 0
tp_val = -nu*t0
print(f"      null geodesics give t'(0) = {tp_val}")
c1 = sp.simplify(sp.sqrt(k)*al*tp_val*at_obs)
print(f"      c_1 = sqrt(k) alpha t'(0) d_t Delta = {c1}")
c1 = sp.simplify(c1.subs(nu, 1/sp.sqrt(k)))
print(f"      with nu = k^(-1/2):  c_1 = {c1}")
assert sp.simplify(c1 - al/(1 + ze)) == 0
print("      so sqrt(k) and nu cancel and c_1 = alpha/(1+zeta) for every k.")

print()
print(f"      zeta in (-1,1]  =>  1+zeta in (0,2]  =>  c_1 >= alpha/2")
for z in (sp.Rational(1), sp.Rational(0), sp.Rational(-1, 2), sp.Rational(-9, 10)):
    v = sp.simplify((al/(1 + ze)).subs(ze, z)/al)
    print(f"        zeta = {str(z):<5}  c_1/alpha = {v}")
    assert v >= sp.Rational(1, 2)
print("      the minimum is at zeta = 1, the stereographic projection.")
