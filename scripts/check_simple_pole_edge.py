"""A projection factor Delta = (x_0 - x_e)/(x - x_e) E(gamma'), x in {gamma', tau}, E even with E(0)=1:
d log Delta / d gamma' at the observer = (dx/dgamma')/(x_e - x_0) > 0, and c1 = sqrt(k) alpha times that.
x = gamma': 1/gamma_k (edge factor, n = 1). x = tau along the cone (1 <= k <= 4, where tau vanishes on the edge),
E = 1/cos: nu (perspective factor at zeta = 0), with shape varrho = sqrt(k) gamma_k.
Counter-check: Delta = 1/(1 - gamma'^2/gamma_k^2) diverges on the chart only at the edge, but its mirror pole at
-gamma_k (E not even) cancels the slope: c1 = 0."""
import sympy as sp

g, gk, t0, nu, a2, a3 = sp.symbols("gamma gamma_k tau_0 nu a2 a3", positive=True)
# generic proper time along the past cone with the slope of the size law, d tau/d gamma' = -nu tau_0 at the observer
tau = t0*(1 - nu*g + a2*g**2 + a3*g**3)

def slope(inv_delta):
    return sp.simplify(sp.diff(-sp.log(inv_delta), g).subs(g, 0))

s_angle = slope(1 - g/gk)
s_time = slope((tau/t0)*sp.cos(g))
s_even = slope(1 - g**2/gk**2)
s_behind = slope(1 + g/gk)  # pole behind the observer
print("angle:", s_angle, " time (zeta = 0):", s_time, " even:", s_even, " pole behind:", s_behind)
assert sp.simplify(s_angle - 1/gk) == 0
assert sp.simplify(s_time - nu) == 0
assert s_even == 0
assert sp.simplify(s_behind + 1/gk) == 0
# the same from the general formula (dx/dgamma')/(x_e - x_0)
assert sp.simplify(sp.diff(tau, g).subs(g, 0)/(0 - t0) - nu) == 0
# zeta = 0 is the perspective factor of eq:perspective: (1 + zeta)/((tau/tau_0) cos + zeta) at zeta = 0
z = sp.symbols("zeta", nonnegative=True)
persp = (1 + z)/((tau/t0)*sp.cos(g) + z)
assert sp.simplify(sp.diff(sp.log(persp), g).subs(g, 0) - nu/(1 + z)) == 0
# shape of the perspective factor at zeta = 0 for general k: varrho = sqrt(k) gamma_k
k, al, gh = sp.symbols("k alpha gh", positive=True)
nuk = 1/sp.sqrt(k)
logD = sp.series(al*sp.log(1/(sp.exp(-(nuk*g + nuk**3*g**3/3))*sp.cos(g))), g, 0, 3).removeO()
logDh = sp.expand(logD.subs(g, gk*gh))
L1, L2 = logDh.coeff(gh, 1), logDh.coeff(gh, 2)
assert sp.simplify(L1 - gk*al/sp.sqrt(k)) == 0 and sp.simplify(2*L2/L1 - sp.sqrt(k)*gk) == 0
print("ok")
