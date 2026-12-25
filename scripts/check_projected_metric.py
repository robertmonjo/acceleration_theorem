# -*- coding: utf-8 -*-
"""The reconstruction in comoving synchronous form, and the projected metric.

A. With tau := t sqrt(g00(r')), the proper time elapsed along the comoving line at r' since t = 0,
   the reconstruction of Eq. (metric) is g = dtau^2 - tau^2 htilde, with htilde a Riemannian metric
   on the comoving space independent of tau: no cross term, and
       htilde = B(r')^2 dr'^2 + S(r')^2 dOmega^2,   S = r'/sqrt(g00).
B. Along the past light cone the radial proper distance chi of htilde equals log(1+z), so that
   htilde = dchi^2 + S(chi)^2 dOmega^2 and D_M(z) = S(log(1+z)); at the observer
   S(chi) = chi + (1-k)/6 chi^3 + O(chi^5), whose cubic is the sectional curvature k-1 at the origin.
C. The projected metric g' = dtau^2 - tau^2 (dchi^2 + A(chi)^2 dOmega^2): radial null rays give
   1+z = tau0/tau_e = exp(chi_e), D_A = tau_e A, and with D_L = (1+z)^2 D_A, D_L/(1+z) = A.
   Its comoving congruence is geodesic, shear-free and irrotational, with theta = 3/tau and
   R_{mu nu} U^mu U^nu = 0, for any A.
D. With A = chi + c1 chi^2 + c2 chi^3, the scalar curvature of dchi^2 + A^2 dOmega^2 is
   -16 c1/chi + O(1): finite at the observer iff c1 = 0; and in Cartesian coordinates the metric is
   C^1 at the observer iff c1 = 0.
"""
import sympy as sp
import mpmath as mp
mp.mp.dps = 30

k, t, r, tau = sp.symbols("k t r tau", positive=True)
b = sp.sqrt(1 - k*r**2)
g00 = 1 + 2*(b - 1)/k

print("A. synchronous form")
# coordinates (tau, r): t = tau/sqrt(g00(r)); t0 = 1
T = tau/sp.sqrt(g00)
dT_dtau, dT_dr = sp.diff(T, tau), sp.diff(T, r)
# g = g00 dt^2 - t (2r/b) dt dr - t^2/b^2 dr^2   (t0 = 1); dt = T_tau dtau + T_r dr
g_tt, g_tr, g_rr = g00, -T*r/b, -T**2/b**2          # g_tr is half the coefficient of dt dr
G_tautau = sp.simplify(g_tt*dT_dtau**2)
G_taur = sp.simplify(g_tt*dT_dtau*dT_dr + g_tr*dT_dtau)
G_rr = sp.simplify(g_tt*dT_dr**2 + 2*g_tr*dT_dr + g_rr)
print("   g_tautau =", G_tautau, ",  g_taur =", G_taur)
assert sp.simplify(G_tautau - 1) == 0 and sp.simplify(G_taur) == 0
Bsq = sp.simplify(-G_rr/tau**2)
print("   htilde_rr = B^2 =", Bsq)
assert sp.simplify(sp.diff(Bsq, tau)) == 0
S = r/sp.sqrt(g00)                                   # angular part: t^2 r^2 = tau^2 r^2/g00

print("\nB. chi = log(1+z) and S(chi)")
B = sp.sqrt(Bsq)
# radial null ray in synchronous form: dtau = -tau B dr, so log(tau0/tau_e) = int_0^r B
# and 1+z = t0/(t_e sqrt(g00)) = tau0/tau_e: compare int B with Eq. (lnzangle) numerically
for kv in (1, sp.Rational(3, 2), 2):
    Bn = sp.lambdify(r, B.subs(k, kv), "mpmath")
    nu = 1/mp.sqrt(kv)
    def lnz(gam):
        f = lambda x: nu/(nu*mp.sin(x) + mp.sqrt(1 - (1 - mp.cos(x))**2/kv))
        g00n = 1 + 2*(mp.cos(gam) - 1)/kv
        return mp.quad(f, [0, gam]) - mp.log(g00n)/2
    gam = mp.mpf("0.6")
    chi = mp.quad(Bn, [0, nu*mp.sin(gam)])
    print(f"   k={kv}: chi = {mp.nstr(chi, 15)}, log(1+z) = {mp.nstr(lnz(gam), 15)}")
    assert abs(chi - lnz(gam)) < 1e-20
# S as a series in chi
x = sp.symbols("x", positive=True)
chi_ser = sp.series(sp.integrate(sp.series(B, r, 0, 7).removeO(), (r, 0, x)), x, 0, 7).removeO()
S_ser = sp.series(S.subs(r, x), x, 0, 7).removeO()
c = sp.symbols("c", positive=True)
# invert chi(x) to x(chi) to order 5
a1, a3, a5 = sp.symbols("a1 a3 a5")
xc = a1*c + a3*c**3 + a5*c**5
eqs = sp.Poly(sp.expand(sp.series(chi_ser.subs(x, xc), c, 0, 6).removeO() - c), c).all_coeffs()
sol = sp.solve([sp.expand(sp.series(chi_ser.subs(x, xc), c, 0, 6).removeO() - c).coeff(c, n) for n in (1, 3, 5)], [a1, a3, a5], dict=True)
sol = [s for s in sol if s[a1] == 1][0]
S_chi = sp.expand(sp.series(S_ser.subs(x, xc.subs(sol)), c, 0, 6).removeO())
print("   S(chi) =", sp.factor(S_chi.coeff(c, 1)), "chi +", sp.factor(S_chi.coeff(c, 3)), "chi^3 + ...")
assert S_chi.coeff(c, 1) == 1 and S_chi.coeff(c, 2) == 0 and sp.simplify(S_chi.coeff(c, 3) - (1 - k)/6) == 0
print("   k=1: chi^5 coefficient =", sp.simplify(S_chi.coeff(c, 5).subs(k, 1)))

print("\nC. the projected metric")
ch, th, ph = sp.symbols("chi theta phi", positive=True)
Af = sp.Function("A")(ch)
coords = [tau, ch, th, ph]
gp = sp.diag(1, -tau**2, -tau**2*Af**2, -tau**2*Af**2*sp.sin(th)**2)
ginv = gp.inv()
def christoffel(g, ginv, X):
    n = len(X)
    return [[[sp.simplify(sum(ginv[a, d]*(sp.diff(g[d, b], X[cc]) + sp.diff(g[d, cc], X[b]) - sp.diff(g[b, cc], X[d])) for d in range(n))/2)
              for cc in range(n)] for b in range(n)] for a in range(n)]
Gam = christoffel(gp, ginv, coords)
# U = d/dtau: geodesic iff Gamma^a_{tau tau} = 0
assert all(sp.simplify(Gam[a][0][0]) == 0 for a in range(4))
theta = sp.simplify(sum(Gam[a][a][0] for a in range(4)))
print("   theta =", theta)
assert sp.simplify(theta - 3/tau) == 0
def ricci(g, Gam, X):
    n = len(X)
    R = sp.zeros(n)
    for b in range(n):
        for cc in range(n):
            R[b, cc] = sp.simplify(sum(sp.diff(Gam[a][b][cc], X[a]) for a in range(n)) - sum(sp.diff(Gam[a][b][a], X[cc]) for a in range(n))
                                   + sum(Gam[a][a][d]*Gam[d][b][cc] for a in range(n) for d in range(n))
                                   - sum(Gam[a][cc][d]*Gam[d][b][a] for a in range(n) for d in range(n)))
    return R
Ric = ricci(gp, Gam, coords)
print("   R_{mu nu} U^mu U^nu =", sp.simplify(Ric[0, 0]))
assert sp.simplify(Ric[0, 0]) == 0
# shear: nabla_b U_a = -Gamma^tau_{ab} (U_a = delta^tau_a); for b,a spatial it equals g_ab/tau,
# which is (theta/3) times the projector g_ab - U_a U_b: no shear, no vorticity
for a_ in range(1, 4):
    for b_ in range(1, 4):
        assert sp.simplify(-Gam[0][a_][b_] - gp[a_, b_]/tau) == 0
assert all(sp.simplify(Gam[0][0][b_]) == 0 for b_ in range(4))
print("   nabla_b U_a = (theta/3)(g_ab - U_a U_b): shear-free and irrotational, for every A")
# redshift and distances
print("   radial null rays: dtau = -tau dchi, so 1+z = tau0/tau_e = exp(chi_e); D_A = tau_e A(chi_e),")
print("   D_L/(1+z) = (1+z) D_A = A(chi_e)")

print("\nD. a non-zero c1 at the observer")
c1, c2 = sp.symbols("c1 c2", real=True)
A = ch + c1*ch**2 + c2*ch**3
R3 = sp.simplify(2*(1 - sp.diff(A, ch)**2)/A**2 - 4*sp.diff(A, ch, 2)/A)
lead = sp.limit(R3*ch, ch, 0)
print("   chi * R3 -> ", lead)
assert sp.simplify(lead + 16*c1) == 0
R3c0 = sp.limit(R3.subs(c1, 0), ch, 0)
print("   at c1 = 0, R3(0) =", R3c0)
# Cartesian components: h_ij = delta_ij + (A^2/chi^2 - 1)(delta_ij - n_i n_j); its derivative at the
# origin along direction n: d/dchi of (A^2/chi^2 - 1) at 0 is 2 c1, times the projector, which depends
# on the direction of approach, so h_ij is C^1 at the origin iff c1 = 0
m = sp.series(A**2/ch**2 - 1, ch, 0, 2).removeO()
print("   A^2/chi^2 - 1 =", sp.expand(m))
assert sp.expand(m).coeff(ch, 1) == 2*c1
print("\nALL CHECKS PASSED.")
