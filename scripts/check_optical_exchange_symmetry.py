"""The emitter-observer exchange sigma(z) = -z/(1+z) with the optical base D_M = r'/sqrt(g00).

The arc base is the main one of the manuscripts (check_arc_base.py, check_arc_inverse.py); this script
checks the optical base, which they give as the alternative.

A. log(1+z), written as a function of the angle gamma' along the past light cone (Eq. lnzangle of
   the main manuscript), is exactly odd in gamma' for every k: the even part of the null-cone
   integral is (1/2) log g00, which the redshift factor removes.  Hence any distance that is odd in
   gamma' is odd under sigma, to all orders.  Both the arc d = nu gamma' and the transverse
   comoving distance D_M = nu sin(gamma')/sqrt(g00) are odd in gamma'.
B. The series of D_M in z and in zhat = z/(1+z) through z^7, for general k; the zhat coefficients
   are the z coefficients with the sign of every even order reversed.
C. What oddness costs a general distance series: q_0 = 0 at second order, nothing at odd orders,
   and a_4 = (j_0 - 1)/4 at fourth order once q_0 = 0.  The base has j_0 = k - 1, a_4 = (k-2)/4.
D. The defect of the inferred distance D_app = D_M p(d)/d: D_app(sigma z) + D_app(z) =
   (D_M/d) [p(d) + p(-d)], so only the even part of p enters, with leading term 2 c_1 D_M^2.
"""
import sympy as sp

g, x, z, y = sp.symbols("gamma x z zhat")
k = sp.Symbol("k", positive=True)
nu = 1/sp.sqrt(k)
N = 8                                    # series order in gamma' and in z (through z^7)

g00 = lambda a: 1 + 2*(sp.cos(a) - 1)/k
h = lambda a: nu/(nu*sp.sin(a) + sp.sqrt(1 - (1 - sp.cos(a))**2/k))

print("=" * 88)
print("A. exact oddness of log(1+z) and of D_M in the angle")
print("=" * 88)
# odd part of the integrand difference: h(x) - h(-x) = -2 nu^2 sin x / g00(x)
diff = sp.together(h(x) - h(-x)) - (-2*nu**2*sp.sin(x)/g00(x))
ser = sp.series(diff, x, 0, 12).removeO()
assert sp.simplify(sp.expand(ser)) == 0
for kv, xv in ((1, sp.Rational(1, 3)), (sp.Rational(3, 2), sp.Rational(2, 5)), (2, sp.Rational(7, 10))):
    assert abs(sp.N(diff.subs({k: kv, x: xv}), 40)) < 1e-30
# and its antiderivative: -int nu^2 sin x / g00 dx = (1/2) log g00
assert sp.simplify(sp.diff(sp.log(g00(x))/2, x) - (-nu**2*sp.sin(x)/g00(x))) == 0
print("  h(x) - h(-x) = -2 nu^2 sin x / g00(x), and d/dx [log(g00)/2] = -nu^2 sin x / g00:")
print("  the even part of int_0^gamma h is (1/2) log g00, cancelled by -(1/2) log g00 in log(1+z).")
lnz = sp.series(sp.integrate(sp.series(h(x), x, 0, N + 1).removeO(), (x, 0, g))
                - sp.log(g00(g))/2, g, 0, N + 1).removeO()
lnz = sp.expand(lnz)
for n in range(0, N + 1, 2):
    assert sp.simplify(lnz.coeff(g, n)) == 0
# the same function from Eq. xi of the supplementary material in r': with r' = nu sin(gamma') the integrand is
# nu sqrt(1 - (1-cos)^2/k)/g00, even in the angle
xi_ang = nu*sp.sqrt(1 - (1 - sp.cos(x))**2/k)/g00(x)
assert sp.simplify(xi_ang.subs(x, -x) - xi_ang) == 0
xi_s = sp.expand(sp.integrate(sp.series(xi_ang, x, 0, N + 1).removeO(), (x, 0, g)))
assert all(sp.simplify(xi_s.coeff(g, n) - lnz.coeff(g, n)) == 0 for n in range(N + 1))
print("  Eq. xi in the angle: integrand nu sqrt(1-(1-cos)^2/k)/g00, even; its integral equals log(1+z)")
print("  series check: every even coefficient of log(1+z) in gamma' vanishes through order", N)
DM = sp.expand(sp.series(nu*sp.sin(g)/sp.sqrt(g00(g)), g, 0, N + 1).removeO())
for n in range(0, N + 1, 2):
    assert sp.simplify(DM.coeff(g, n)) == 0
assert sp.simplify(sp.expand(nu*sp.sin(-g)/sp.sqrt(g00(-g)) + nu*sp.sin(g)/sp.sqrt(g00(g)))) == 0
print("  D_M = nu sin(gamma')/sqrt(g00) is odd in gamma' exactly (sin odd, g00 even).")
# D_M in terms of the arc d = nu gamma'
d = sp.Symbol("d")
DMd = sp.expand(sp.series((nu*sp.sin(g)/sp.sqrt(g00(g))).subs(g, d/nu), d, 0, 6).removeO())
assert sp.simplify(DMd.coeff(d, 3) - (sp.Rational(1, 2) - k/6)) == 0
print("  D_M = d + (1/2 - k/6) d^3 + O(d^5)")

print()
print("=" * 88)
print("B. D_M in z and in zhat, through z^7")
print("=" * 88)
# invert L = lnz(gamma) for gamma(L), odd series
L = sp.Symbol("L")
b = sp.symbols("b1:%d" % N)
gL = sum(b[i]*L**(i + 1) for i in range(N - 1))
comp = sp.expand(sp.series(lnz.subs(g, gL), L, 0, N).removeO())
sol = sp.solve([comp.coeff(L, 1) - 1] + [comp.coeff(L, m) for m in range(2, N)], list(b), dict=True)[0]
gL = gL.subs(sol)
GL = sp.expand(sp.series(DM.subs(g, gL), L, 0, N).removeO())
for n in range(0, N, 2):
    assert sp.simplify(GL.coeff(L, n)) == 0
DMz = sp.expand(sp.series(GL.subs(L, sp.log(1 + z)), z, 0, N).removeO())
cz = [sp.factor(sp.simplify(DMz.coeff(z, n))) for n in range(1, N)]
DMy = sp.expand(sp.series(DMz.subs(z, y/(1 - y)), y, 0, N).removeO())
cy = [sp.factor(sp.simplify(DMy.coeff(y, n))) for n in range(1, N)]
print(f"  {'n':>3} | {'coefficient of z^n':>32} | {'coefficient of zhat^n':>32}")
for n in range(1, N):
    print(f"  {n:>3} | {str(cz[n-1]):>32} | {str(cy[n-1]):>32}")
    assert sp.simplify(cy[n-1] - (-1)**(n + 1)*cz[n-1]) == 0
expected = {1: 1, 2: sp.Rational(-1, 2), 3: sp.Rational(1, 2) - k/6, 4: (k - 2)/4}
for n, v in expected.items():
    assert sp.simplify(cz[n-1] - v) == 0
print("  zhat coefficients = z coefficients times (-1)^(n+1).")
# the arc through the same inversion reproduces Eq. dbase of the main manuscript
dz_arc = sp.expand(sp.series((nu*gL).subs(L, sp.log(1 + z)), z, 0, 6).removeO())
assert sp.simplify(dz_arc - (z - z**2/2 + z**4/4 + (k/24 - sp.Rational(1, 4))*z**5)) == 0
# the radial coordinate r' = nu sin(gamma') as a distance: q = 0 and j = k + 2
rz = sp.expand(sp.series((nu*sp.sin(gL)).subs(L, sp.log(1 + z)), z, 0, 4).removeO())
j_r = sp.simplify(12*rz.coeff(z, 2)**2 + 4*rz.coeff(z, 2) - 6*rz.coeff(z, 3) + 1)
assert rz.coeff(z, 2) == sp.Rational(-1, 2) and sp.simplify(j_r - (k + 2)) == 0
j_arc = sp.simplify(12*dz_arc.coeff(z, 2)**2 + 4*dz_arc.coeff(z, 2) - 6*dz_arc.coeff(z, 3) + 1)
j_DM = sp.simplify(12*cz[1]**2 + 4*cz[1] - 6*cz[2] + 1)
assert j_arc == 2 and sp.simplify(j_DM - (k - 1)) == 0
print("  base jerks: arc j = 2, radial coordinate r' j = k + 2, D_M j = k - 1 (all with q = 0)")
# independent numerical control: quadrature of Eq. lnzangle, exact D_M, against the series
import mpmath as mp
mp.mp.dps = 30
for kv, gv in ((1, mp.mpf("0.06")), (mp.mpf("1.7"), mp.mpf("0.05"))):
    nuv = 1/mp.sqrt(kv)
    hv = lambda t: nuv/(nuv*mp.sin(t) + mp.sqrt(1 - (1 - mp.cos(t))**2/kv))
    gv00 = 1 + 2*(mp.cos(gv) - 1)/kv
    zv = mp.e**(mp.quad(hv, [0, gv]) - mp.log(gv00)/2) - 1
    DMv = nuv*mp.sin(gv)/mp.sqrt(gv00)
    serv = sum(mp.mpf(sp.N(cz[n-1].subs(k, sp.nsimplify(str(kv))), 30))*zv**n for n in range(1, N))
    assert abs(DMv - serv) < 10*zv**N, (kv, DMv - serv)
print("  numerical quadrature of the null cone reproduces the series (k = 1 and k = 1.7).")
lhs = sp.expand(sp.series(DMz.subs(z, -z/(1 + z)), z, 0, N).removeO() + DMz)
assert sp.simplify(lhs) == 0
print("  D_M(sigma(z)) + D_M(z) = 0 through z^7, for every k.")
# at k = 1, D_M agrees with log(1+z) through z^4 and departs at z^5
dif1 = sp.expand(sp.series(DMz.subs(k, 1) - sp.log(1 + z), z, 0, N).removeO())
print("  at k = 1, D_M(z) - log(1+z) =", dif1)
assert all(dif1.coeff(z, n) == 0 for n in range(1, 5)) and dif1.coeff(z, 5) != 0

print()
print("=" * 88)
print("C. the cost of the symmetry for a general series")
print("=" * 88)
q0, j0, a4 = sp.symbols("q_0 j_0 a_4", real=True)
gen = z - (1 + q0)/2*z**2 + (2 + 4*q0 + 3*q0**2 - j0)/6*z**3 + a4*z**4
defect = sp.expand(sp.series(gen.subs(z, -z/(1 + z)), z, 0, 5).removeO() + gen)
assert sp.solve(defect.coeff(z, 2), q0) == [0]
assert sp.simplify(defect.coeff(z, 3).subs(q0, 0)) == 0
sa4 = sp.solve(defect.coeff(z, 4).subs(q0, 0), a4)[0]
print("  order 2: q_0 = 0;  order 3: no condition;  order 4 at q_0 = 0: a_4 =", sa4)
assert sp.simplify(sa4 - (j0 - 1)/4) == 0
assert sp.simplify(sa4.subs(j0, k - 1) - cz[3]) == 0
assert sp.simplify(sa4.subs(j0, 2) - sp.Rational(1, 4)) == 0
print("  base: j_0 = k - 1 and a_4 = (k - 2)/4, so the fourth-order condition holds identically.")

print()
print("=" * 88)
print("D. the defect of D_app = D_M p(d)/d")
print("=" * 88)
c1, c2, c3, c4 = sp.symbols("c_1 c_2 c_3 c_4", real=True)
p = lambda u: u + c1*u**2 + c2*u**3 + c3*u**4 + c4*u**5
# d and D_M are both odd under sigma, so D_app(sigma z) = (-D_M) p(-d)/(-d) = D_M p(-d)/d
DMs = sp.Symbol("D_M")
defect_app = sp.simplify(DMs*p(-d)/d + DMs*p(d)/d)
assert sp.simplify(defect_app - DMs*(2*c1*d**2 + 2*c3*d**4)/d) == 0
# in the variable D_M: d = D_M - a D_M^3 + ...
a = sp.Rational(1, 2) - k/6
dofD = DMs - a*DMs**3
lead = sp.expand(sp.series(defect_app.subs(d, dofD), DMs, 0, 5).removeO())
print("  D_app(sigma z) + D_app(z) = (D_M/d)(p(d) + p(-d)) =", sp.collect(lead, DMs))
assert sp.simplify(lead.coeff(DMs, 2) - 2*c1) == 0 and lead.coeff(DMs, 3) == 0
assert c2 not in lead.free_symbols and c4 not in lead.free_symbols
print("  leading term 2 c_1 D_M^2; c_2 and c_4 cancel exactly.")
print("\nALL CHECKS PASSED.")
