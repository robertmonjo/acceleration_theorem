"""Proposition prop:extension: the continuation of the identification along the constant-tau slices.

Symbolic, for g_A = A(tau)^2 dtau^2 - tau^2 (dchi^2 + S(chi)^2 dOmega^2) with A and S arbitrary:
  1. U = A^-1 d_tau is geodesic (acceleration zero), with expansion theta = 3/(A tau);
  2. R_{mu nu} U^mu U^nu = 3 q_A H_A^2, with H_A = 1/(A tau) the Hubble rate in the clock time t_A = int A dtau and
     q_A = -1 - dH_A/dt_A / H_A^2, for every S (the comoving space need not be of constant curvature);
  3. in the redshift z = 1/tau - 1: H_A = (1+z)/A, q_A = (1+z) dlog H_A/dz - 1, and d log A/d log tau = q_A;
  4. A = 1 gives R_uu = 0 and H_A = 1 + z, the projected metric g' of Eq. (projmetric);
  5. the Lie identity L_xi g_A - 2 g_A = 2 q_A A^2 dtau^2 for xi = tau d_tau.
Numerical, for two lapses (the flat continuation A = (1+z)/E(z) with E the comparator of Omega_m = 0.306312, and a
smooth lapse with A(1) = 1 unrelated to any distance law):
  6. a radial null geodesic integrated from the full geodesic equations of g_A (no conserved quantity used) keeps
     g_A(p, p) = 0, satisfies dchi/dtau = -A/tau, and the frequency g_A(U, p) measured by the comoving observers
     grows as 1/tau, so that 1 + z = 1/tau_e for every A;
  7. the domain of the flat member: there S_A is the identity, chi_A = D_app and A = (1+z) dD_app/dz, so A > 0 is
     dD_app/dz > 0. Strict monotonicity is not enough: D(z) = z - z^2/b + z^3/(3 b^2) is strictly increasing,
     but D'(b) = 0, where the lapse vanishes and H_A = (1+z)/A diverges.
Numerical checks of the flat member (redshift, H_app, D_app) are in check_integrated_time.py, and of the split lapse
in check_split_lapse.py.
"""
import sympy as sp
from constants import OM_APP

tau, chi, th, ph = sp.symbols("tau chi theta phi", positive=True)
A = sp.Function("A")(tau)
S = sp.Function("S")(chi)
x = [tau, chi, th, ph]
g = sp.diag(A**2, -tau**2, -tau**2*S**2, -tau**2*S**2*sp.sin(th)**2)
gi = g.inv()
n = 4
Gam = [[[sp.simplify(sum(gi[a, d]*(sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
                         for d in range(n))/2) for c in range(n)] for b in range(n)] for a in range(n)]


def ricci(b, c):
    return sp.simplify(sum(sp.diff(Gam[a][b][c], x[a]) - sp.diff(Gam[a][b][a], x[c])
                           + sum(Gam[a][a][d]*Gam[d][b][c] - Gam[a][c][d]*Gam[d][b][a] for d in range(n))
                           for a in range(n)))


U = [1/A, 0, 0, 0]
acc = [sp.simplify(sum(U[b]*(sp.diff(U[a], x[b]) + sum(Gam[a][b][c]*U[c] for c in range(n))) for b in range(n)))
       for a in range(n)]
theta = sp.simplify(sum(sp.diff(U[a], x[a]) + sum(Gam[a][a][b]*U[b] for b in range(n)) for a in range(n)))
Ruu = sp.simplify(ricci(0, 0)*U[0]**2)
HA = 1/(A*tau)
dt = lambda f: sp.diff(f, tau)/A                       # d/dt_A
qA = sp.simplify(-1 - dt(HA)/HA**2)
print("acceleration:", acc, " theta:", theta)
print("R_uu - 3 q_A H_A^2 =", sp.simplify(Ruu - 3*qA*HA**2))
print("d log A/d log tau - q_A =", sp.simplify(tau*sp.diff(A, tau)/A - qA))
assert all(a == 0 for a in acc) and sp.simplify(theta - 3*HA) == 0
assert sp.simplify(Ruu - 3*qA*HA**2) == 0 and sp.simplify(tau*sp.diff(A, tau)/A - qA) == 0

# in the redshift: H_A(z) = (1+z)/A and q_A = (1+z) dlog H_A/dz - 1
z = sp.symbols("z", positive=True)
a = sp.Function("a")                                    # A as a function of z
Hz = (1 + z)/a(z)
q_z = sp.simplify((1 + z)*sp.diff(sp.log(Hz), z) - 1)
q_tau = sp.simplify(qA.subs(A, a(1/tau - 1)).doit().subs(tau, 1/(1 + z)))
print("q_A(tau) - [(1+z) dlog H_A/dz - 1] =", sp.simplify(q_tau - q_z))
assert sp.simplify(q_tau - q_z) == 0
assert sp.simplify(Ruu.subs(A, 1).doit()) == 0

# Lie derivative along xi = tau d_tau: L_xi g_A - 2 g_A = 2 q_A A^2 dtau^2 (only the tau-tau component survives)
xi = [tau, 0, 0, 0]
Lg = sp.zeros(4, 4)
for a_ in range(n):
    for b_ in range(n):
        Lg[a_, b_] = sum(xi[c]*sp.diff(g[a_, b_], x[c]) + g[c, b_]*sp.diff(xi[c], x[a_]) + g[a_, c]*sp.diff(xi[c], x[b_])
                         for c in range(n))
D = sp.simplify(Lg - 2*g)
print("L_xi g_A - 2 g_A, tau-tau component - 2 q_A A^2 =", sp.simplify(D[0, 0] - 2*qA*A**2))
assert sp.simplify(D[0, 0] - 2*qA*A**2) == 0 and all(sp.simplify(D[i, j]) == 0 for i in range(n) for j in range(n) if (i, j) != (0, 0))

# ---------------- numerical: radial null geodesics of g_A ----------------
import numpy as np
from scipy.integrate import solve_ivp, quad

OM = OM_APP


def lapse_flat(t):
    zz = 1 / t - 1
    return (1 + zz) / np.sqrt(OM * (1 + zz) ** 3 + 1 - OM)


def lapse_smooth(t):
    return np.exp(0.4 * (1 - t) - 0.7 * (1 - t) ** 2) * (1 + 0.2 * np.sin(3 * (1 - t)))


def dlog(f, t, h=1e-6):
    return (np.log(f(t + h)) - np.log(f(t - h))) / (2 * h)


for name, Af in (("flat continuation", lapse_flat), ("smooth lapse", lapse_smooth)):
    assert abs(Af(1.0) - 1) < 1e-14

    def rhs(lam, y):
        t, c, pt, pc = y
        a = Af(t)
        dA = dlog(Af, t) * a
        # Christoffel symbols of g_A on the radial plane: G^t_tt = A'/A, G^t_cc = t/A^2, G^c_tc = 1/t
        return [pt, pc, -(dA / a) * pt ** 2 - (t / a ** 2) * pc ** 2, -2 * pt * pc / t]

    # past-directed ray arriving at the observer (tau = 1, chi = 0); null: A^2 pt^2 = tau^2 pc^2
    y0 = [1.0, 0.0, -1.0, Af(1.0)]
    stop = lambda lam, y: y[0] - 0.25
    stop.terminal = True
    sol = solve_ivp(rhs, (0, 50), y0, events=stop, rtol=1e-11, atol=1e-13, dense_output=True)
    lam = np.linspace(0, sol.t[-1], 400)
    t, c, pt, pc = sol.sol(lam)
    A_t = np.array([Af(v) for v in t])
    null = np.max(np.abs(A_t ** 2 * pt ** 2 - t ** 2 * pc ** 2))
    slope = np.max(np.abs(pc / pt + A_t / t))
    freq = A_t * pt                                  # g_A(U, p) with U = A^-1 d_tau
    redshift = np.max(np.abs(freq / freq[0] - 1 / t))
    chi_int = np.array([quad(lambda v: Af(v) / v, x, 1, epsabs=1e-13)[0] for x in t[::40]])
    radial = np.max(np.abs(c[::40] - chi_int))
    print(f"{name}: |g(p,p)| {null:.1e}, |dchi/dtau + A/tau| {slope:.1e}, |nu/nu_0 - 1/tau| {redshift:.1e}, "
          f"|chi - int A dtau/tau| {radial:.1e}")
    assert null < 1e-8 and slope < 1e-8 and redshift < 1e-8 and radial < 1e-8

# ---------------- domain of the flat member ----------------
zg = np.linspace(0, 3, 3001)
Dp = 1 / np.sqrt(OM * (1 + zg) ** 3 + 1 - OM)           # dD_app/dz of the comparator
A_flat = (1 + zg) * Dp
assert np.all(A_flat > 0) and np.max(np.abs(A_flat - lapse_flat(1 / (1 + zg)))) < 1e-14
b = 0.8
Dprime = lambda zz: 1 - 2 * zz / b + zz ** 2 / b ** 2    # D(z) = z - z^2/b + z^3/(3 b^2), D'(0) = 1
assert np.all(np.diff(zg - zg ** 2 / b + zg ** 3 / (3 * b ** 2)) > 0)   # strictly increasing
assert abs(Dprime(b)) < 1e-15 and (1 + b) * Dprime(b) == 0.0         # the lapse vanishes at z = b
print(f"domain: A = (1+z) dD_app/dz > 0 for the comparator; the strictly increasing D with D'({b}) = 0 gives A = 0")
print("ok")
