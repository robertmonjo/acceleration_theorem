"""Where does alpha sit in item (ii) of Proposition (parity)?

The proposition states c_1 = sqrt(k) alpha t'(0) d_t Delta, with Delta the base projection factor
and Delta^alpha the distortion.  Since alpha appears explicitly, the question is whether the
derivative should be of Delta or of Delta^alpha.  Only one of the two can be right, and writing
both the factor alpha and the derivative of Delta^alpha would count alpha twice.

The test expands the identification of Eq. (idfactor) along the light cone with a general Delta,
even in gamma' by regularity, and reads the quadratic coefficient off the series.
"""
import sympy as sp

g, k, al = sp.symbols("gamma k alpha", positive=True)
t0, tp = sp.symbols("t_0 tp", real=True)          # tp stands for t'(0)
dt, dgg = sp.symbols("Delta_t Delta_gg", real=True)   # d_t Delta and d^2_gg Delta at the observer

# the base factor along the light cone: Delta(t(gamma'), gamma'), normalised and even in gamma'
#   Delta(t_0,0) = 1,  d_gamma Delta(t,0) = 0 for every t,  t(gamma') = t_0 + tp gamma' + ...
Delta = 1 + dt*(tp*g) + dgg*g**2/2 + sp.Rational(0)   # no linear term in gamma' by evenness
D = sp.series(Delta**al, g, 0, 3).removeO()           # the distortion Delta^alpha
F = sp.expand(sp.series(g*D, g, 0, 3).removeO())      # the identification, envelope irrelevant here

c1_ang = sp.simplify(F.coeff(g, 2))
print("=" * 92)
print("A. the angular quadratic coefficient")
print("=" * 92)
print(f"  identification  gamma' Delta^alpha  =  {F}")
print(f"  c_1 (angular)   = {c1_ang}")
assert sp.simplify(c1_ang - al*tp*dt) == 0
print("                  = alpha t'(0) d_t Delta")

print()
print("=" * 92)
print("B. the same thing written with the derivative of the distortion")
print("=" * 92)
Dt_alpha = sp.simplify(sp.diff(Delta**al, dt)*0 + al*Delta**(al-1)*dt)   # d_t (Delta^alpha)
at_obs = sp.simplify(Dt_alpha.subs(g, 0))
print(f"  d_t(Delta^alpha) at the observer = {at_obs}   (since Delta(t_0,0)=1)")
assert sp.simplify(at_obs - al*dt) == 0
print("  so  t'(0) d_t(Delta^alpha) = alpha t'(0) d_t Delta : the two readings agree,")
print("  and alpha is carried EITHER by the explicit factor OR by the exponent, never by both.")

print()
print("=" * 92)
print("C. the variant the manuscript must not use")
print("=" * 92)
wrong = al*tp*at_obs
print(f"  alpha t'(0) d_t(Delta^alpha) = {sp.simplify(wrong)}")
assert sp.simplify(wrong - al**2*tp*dt) == 0
print("  which is alpha^2 t'(0) d_t Delta, so it counts alpha twice and is wrong.")

print()
print("=" * 92)
print("D. and in distance units")
print("=" * 92)
print(f"  c_1 = sqrt(k) c_1^ang = sqrt(k) alpha t'(0) d_t Delta")
print("  which is what Proposition (parity), item (ii), prints.  No change is needed.")

print()
print("  The second gamma' derivative of Delta does not appear: an even Delta has")
print(f"  no linear term, and the quadratic one enters c_1 as {sp.simplify(sp.diff(c1_ang, dgg))}.")
assert sp.diff(c1_ang, dgg) == 0
