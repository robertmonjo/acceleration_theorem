"""The sigma_t envelope class of Monjo and Campoamor-Stursberg 2023, and the closed form of its published value.

Reference: Monjo and Campoamor-Stursberg 2023, CQG 40, 195006, Appendix A, which generalises the two
identifications of the PRD 2018 into one class,

    f(t_0, r') = sigma_t t_0 trig^{-1} [ gamma' / ( sigma_t (1 - gamma'/gamma_k)^alpha ) ] ,

with trig'(0) = 1 and sigma_t complex.  The two forms of the PRD 2018 are the limits
sigma_t -> +-infinity (no envelope) and sigma_t -> +-2 (the 2 arctan(u/2) one).  The paper then
reports that its constants become real at

    sigma_t = +- 2.416113322(1) i .

This script shows what that number is.  Written as an envelope in the sense of Eq.
eq:idfactor, the class is W(u) = sigma_t arctan(u/sigma_t), whose only
contribution is w_3 = -1/(3 sigma_t^2).  An imaginary sigma_t = i tau is the real odd envelope
tau artanh(u/tau), with w_3 = +1/(3 tau^2) > 0, and tau is fixed in closed form by requiring the
double root of the matching quadratic to sit at zero attributed radiation with the comoving arc d
as base distance (j = 2), as in that appendix.  The closed form agrees with the published number
to nine significant figures, so 2.416113322 is a numerical root of a closed form.

With the optical base D_M of the theorem (j_base = k - 1) the same double root needs instead
w_3 = -1/6 - B^2/216 < 0, a real arctan envelope with sigma_t = u_0 = 1.0985053 (part D).
"""
import sympy as sp
from constants import SIGMA_T_MCS2023

u, tau, sig = sp.symbols("u tau sigma_t")
k = sp.Integer(1)
gk = sp.pi/3
B = 2 + 3*sp.sqrt(k)/gk

print("=" * 94)
print("A. the class, read as an envelope")
print("=" * 94)
Warc = sp.series(sig*sp.atan(u/sig), u, 0, 5).removeO()
print(f"  W(u) = sigma_t arctan(u/sigma_t) = {sp.expand(Warc)}")
assert sp.simplify(Warc.coeff(u, 1) - 1) == 0 and sp.simplify(Warc.coeff(u, 2)) == 0
assert sp.simplify(Warc.coeff(u, 3) + 1/(3*sig**2)) == 0
print("    normalised, odd, and its only contribution is w_3 = -1/(3 sigma_t^2)")
print(f"    sigma_t -> infinity : w_3 -> 0        (variant (a) of the PRD 2018)")
print(f"    sigma_t = 2         : w_3 = {sp.simplify(-1/(3*sp.Integer(2)**2))}     (variant (b) of the PRD 2018)")
assert sp.simplify(-1/(3*sp.Integer(2)**2) + sp.Rational(1, 12)) == 0

print()
Wath = sp.series(tau*sp.atanh(u/tau), u, 0, 5).removeO()
print(f"  sigma_t = i tau gives a REAL odd envelope, since i tau arctan(u/(i tau)) = tau artanh(u/tau):")
assert sp.simplify(sp.I*tau*sp.atan(u/(sp.I*tau)) - tau*sp.atanh(u/tau)) == 0
print(f"    W(u) = tau artanh(u/tau) = {sp.expand(Wath)}")
assert sp.simplify(Wath.coeff(u, 3) - 1/(3*tau**2)) == 0
print("    so w_3 = +1/(3 tau^2) > 0, which is the sign the tangency needs with the comoving")
print("    arc as base, and which no real arctan envelope can supply.")

print()
print("=" * 94)
print("B. tau in closed form, from the radiation-free double root")
print("=" * 94)
w3crit = sp.nsimplify(sp.Rational(1, 6) - B**2/216)          # D = 0 at Omega_r = 0, k = 1, arc base
print(f"  w_3crit = 1/6 - B^2/216 = {sp.simplify(w3crit)}")
print(f"          = {sp.N(w3crit, 15)}")
tau2 = sp.simplify(1/(3*w3crit))
tauval = sp.sqrt(tau2)
closed = 6*sp.pi*sp.sqrt(2)/sp.sqrt(32*sp.pi**2 - 36*sp.pi - 81)
assert sp.simplify(tau2 - 72*sp.pi**2/(32*sp.pi**2 - 36*sp.pi - 81)) == 0
assert sp.simplify(sp.nsimplify(tauval - closed)) == 0 or abs(float(tauval - closed)) < 1e-25
print()
print(f"  tau^2 = 1/(3 w_3crit) = {tau2}")
print(f"  tau   = 6 pi sqrt(2) / sqrt(32 pi^2 - 36 pi - 81)")
print(f"        = {sp.N(tauval, 15)}")
print(f"  published (CQG 40, 195006, Appendix A):  sigma_t = +- {SIGMA_T_MCS2023}(1) i")
d = abs(float(sp.N(tauval, 20)) - SIGMA_T_MCS2023)
print(f"  difference: {d:.3e}")
assert d < 5e-9, "the closed form does not reproduce the published value"

print()
print("=" * 94)
print("C. and it is the radiation-free value, not the Omega_r = 9e-5 one")
print("=" * 94)
Omr = sp.Symbol("Omega_r")
w3_of = (sp.Rational(1, 2) - B**2/72 - Omr)/(3*k)            # from D = 0
print(f"  {'imposed Omega_r':<28} {'w_3':>14} {'tau':>16}")
for nm, v in (("0 (radiation-free)", sp.Integer(0)),
              ("9.0e-5 (quoted context)", sp.Float("9.0e-5")),
              ("1.0e-4", sp.Float("1.0e-4"))):
    w = w3_of.subs(Omr, v)
    t = 1/sp.sqrt(3*w)
    print(f"  {nm:<28} {float(w):>14.10f} {float(t):>16.9f}")
t0 = float(1/sp.sqrt(3*w3_of.subs(Omr, 0)))
t9 = float(1/sp.sqrt(3*w3_of.subs(Omr, sp.Float("9.0e-5"))))
assert abs(t0 - SIGMA_T_MCS2023) < 5e-9 and abs(t9 - SIGMA_T_MCS2023) > 1e-7
print()
print("  Only Omega_r = 0 reproduces the published digits; the value obtained by imposing the")
print("  observed radiation 9e-5 would be 2.41675, which differs in the fifth decimal.  The")
print("  published sigma_t is therefore the exactly radiation-free envelope.")

print()
print("=" * 94)
print("D. with the optical base D_M of the theorem")
print("=" * 94)
w3opt = sp.nsimplify(-sp.Rational(1, 6) - B**2/216)          # omega_r = (k-2)/2 - 3k w_3
assert sp.simplify(w3crit - w3opt - sp.Rational(1, 3)) == 0
u0 = 1/sp.sqrt(-3*w3opt)
print(f"  w_3crit = -1/6 - B^2/216 = {float(w3opt):.10f} < 0")
print(f"  a REAL arctan envelope, sigma_t = u_0 = {float(u0):.10f}")
assert abs(float(w3opt) + 0.2762322767) < 1e-9
assert sp.simplify(u0**2 - 72*sp.pi**2/(40*sp.pi**2 + 36*sp.pi + 81)) == 0
assert abs(float(u0) - 1.0985053115) < 1e-9
print()
print("ALL CHECKS PASSED.")
