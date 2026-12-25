"""Exact symbolic checks for Block B: the projection 2-jet theorem."""

import sympy as sp

z, q_base, alpha = sp.symbols("z q_base alpha", real=True)
ell, nu, c1, p, gamma_max = sp.symbols("ell nu c1 p gamma_max", positive=True)
gamma = sp.symbols("gamma", nonnegative=True)


def trunc(expr, var, order=3):
    return sp.series(expr, var, 0, order).removeO().expand()


# General dimensional theorem.
chi = ell * (z - (1 + q_base) * z**2 / 2)
p_chi = chi + alpha * chi**2
d_base = trunc((1 + z) * chi, z)
d_app = trunc((1 + z) * p_chi, z)
a_app = sp.expand(d_app / ell).coeff(z, 2)
q_app = sp.simplify(1 - 2 * a_app)

assert sp.simplify(q_app - (q_base - 2 * alpha * ell)) == 0

# Angular-to-radial coefficient conversion.
r = nu * ell * sp.sin(gamma)
projection = nu * ell * (gamma + c1 * gamma**2)
gamma_of_r = sp.asin(sp.symbols("r") / (nu * ell))
r_symbol = next(iter(gamma_of_r.free_symbols - {nu, ell}))
projection_r = trunc(projection.subs(gamma, gamma_of_r), r_symbol)
radial_quadratic = sp.simplify(projection_r.coeff(r_symbol, 2))
assert sp.simplify(radial_quadratic - c1 / (nu * ell)) == 0

# Family c1=p/gamma_max.
family = gamma * (1 - gamma / gamma_max) ** (-p)
family_series = trunc(family, gamma)
family_c1 = sp.simplify(family_series.coeff(gamma, 2))
assert family_c1 == p / gamma_max

# Three adversarial cases.
case_positive = sp.simplify(family_c1.subs({p: 1, gamma_max: sp.pi}))
case_different = sp.simplify(family_c1.subs({p: 1, gamma_max: sp.pi / 2}))
zero_map = gamma + gamma**3 / (gamma_max - gamma)
case_zero = sp.series(zero_map / gamma, gamma, 0, 3).removeO().expand().coeff(gamma, 1)
zero_prime = sp.factor(sp.diff(zero_map, gamma))
zero_second = sp.factor(sp.diff(zero_map, gamma, 2))

assert case_positive == 1 / sp.pi
assert case_different == 2 / sp.pi
assert case_zero == 0
assert sp.simplify(zero_prime - (1 + gamma**2 * (3 * gamma_max - 2 * gamma) /
                                (gamma_max - gamma)**2)) == 0
assert sp.simplify(zero_second - (2 * gamma * (3 * gamma_max**2 -
                                3 * gamma_max * gamma + gamma**2) /
                                (gamma_max - gamma)**3)) == 0
assert sp.limit(zero_map, gamma, gamma_max, dir="-") == sp.oo

print("PASS general: q_app =", q_app)
print("PASS radial coefficient alpha =", radial_quadratic)
print("PASS PRD-family c1 =", family_c1)
print("PASS cases: c1 =", case_positive, ",", case_zero, ",", case_different)
print("PASS zero case: derivative/convexity factorizations and divergent limit")
print("No value of q_base was assumed.")
