"""Can the projection be read as a change of coordinates into an accelerating FLRW?

Test 1: does R of the hyperconical metric depend on r'?  A homogeneous FLRW has R constant
        on each slice. A scalar cannot be variable and constant at the same time.
Test 2: what are the two values of R, and what would equality require?
"""
import sympy as sp
from constants import OM_PRD2018

t, r, th, nu = sp.symbols('t r theta nu', positive=True)
ph = sp.Symbol('phi'); X = [t, r, th, ph]
b = sp.sqrt(1 - r**2/nu**2); A = 2*nu**2*(b-1)+1
g = sp.Matrix([[A, -t*r/b, 0, 0], [-t*r/b, -t**2/b**2, 0, 0],
               [0, 0, -t**2*r**2, 0], [0, 0, 0, -t**2*r**2*sp.sin(th)**2]])
gi = g.inv(); n = 4
Gam = [[[sp.cancel(sum(gi[a,d]*(sp.diff(g[d,bb],X[c])+sp.diff(g[d,c],X[bb])
        -sp.diff(g[bb,c],X[d])) for d in range(n))/2) for c in range(n)]
        for bb in range(n)] for a in range(n)]
Ric = sp.zeros(n,n)
for bb in range(n):
    for d in range(n):
        acc = 0
        for a in range(n):
            e = sp.diff(Gam[a][bb][d],X[a]) - sp.diff(Gam[a][bb][a],X[d])
            e += sum(Gam[a][a][kk]*Gam[kk][bb][d]-Gam[a][d][kk]*Gam[kk][bb][a] for kk in range(n))
            acc += e
        Ric[bb,d] = sp.cancel(acc)
S = sp.cancel(sum(gi[i,j]*Ric[i,j] for i in range(n) for j in range(n)))

print("=" * 76)
print("TEST 1: does R of the hyperconical metric vary with r' ?")
print("=" * 76)
R_obs = sp.simplify(sp.limit(S.subs(t,1), r, 0))
print("  R as r'->0 :", R_obs, " = -6k/t^2  with k=1/nu^2")
assert sp.simplify(R_obs + 6/nu**2) == 0
Rvals = []
print(f"  {'r':>6}{'R (nu=0.8, t=1)':>20}")
for rv in ['0','0.1','0.2','0.3','0.4','0.5']:
    v = sp.limit(S.subs({nu:sp.Rational(4,5), t:1}), r, sp.Rational(rv)) if rv=='0' \
        else S.subs({nu:sp.Rational(4,5), t:1, r:sp.Rational(rv)})
    print(f"  {float(sp.Rational(rv)):>6.2f}{float(v):>20.6f}")
    Rvals.append(float(v))
assert abs(Rvals[0] + 6/0.64) < 1e-9                       # -6k at the observer, nu = 0.8
assert all(b_ > a_ for a_, b_ in zip(Rvals, Rvals[1:]))    # R varies (grows) with r'
assert Rvals[-1] - Rvals[0] > 1.0
print("  => R depends on r'. A homogeneous FLRW has R uniform on each slice.")
print("     A SCALAR cannot be variable in one chart and constant in another.")
print("     So the projection cannot be a change of coordinates into an FLRW.")

print()
print("=" * 76)
print("TEST 2: the two scalars, and what equality would require")
print("=" * 76)
k, q, H0 = sp.symbols('k q H_0', positive=True), sp.Symbol('q', real=True), sp.Symbol('H_0', positive=True)
kk = sp.Symbol('k', positive=True)
print("  hyperconical at the origin: R = -6 k H_0^2        (H_0 = 1/t_o)")
print("  inferred flat FLRW:         R = -6 (1-q) H_0^2")
print("     [from R = -6(a''/a + H^2) and a''/a = H_0^2(OL - Om/2) = -q H_0^2]")
print("  equality  <=>  k = 1 - q  <=>  q = 1 - k")
assert sp.solve(sp.Eq(-6*kk*H0**2, -6*(1 - q)*H0**2), q) == [1 - kk]
print()
Om = sp.Float(str(OM_PRD2018)); q0 = sp.Rational(3,2)*Om - 1
print(f"  with q_0 = 3 Omega_m/2 - 1 at the Omega_m of PRD 2018, q_0 = {float(q0):.4f}:  k = 1 - q_0 = {float(1-q0):.4f}"
      f"  ->  nu = {float(1/sp.sqrt(1-q0)):.4f}")
print(f"  with k = 1 (the value of PRD 2018):  equality would require q = 0.")
assert abs(float(q0) + 0.540712) < 1e-6 and abs(float(1 - q0) - 1.540712) < 1e-6
print()
print("  So 'same R' assigns the FLRW parameter q_R = 1-k.")
print("  Identifying q_R with the observed kinematic q is an extra condition: it does not")
print("  follow from the algebra, nor from sharing a stage before projecting.")
print()
print("ALL CHECKS PASSED.")
