# -*- coding: utf-8 -*-
"""What exactly is g00 of the reconstructed metric?  It is not g00.

eq:metric of theorem.tex, signature (+,-,-,-):

    g = g00 dt^2 - (t/t_0)(2r'/b) dt dr' - (t^2/t_0^2)(1/b^2) dr'^2 - (t^2/t_0^2) r'^2 dOmega_2^2

ADM form:  g = N^2 dt^2 - gamma_ij (dx^i + beta^i dt)(dx^j + beta^j dt)

The cross term dt dr' means that a SHIFT is present, so g_00 = N^2 - gamma_ij beta^i beta^j != N^2.
"""
import sympy as sp

t, t0, r, k = sp.symbols("t t_0 r k", positive=True)
b = sp.sqrt(1 - k * r**2)
g00 = 1 + 2 * (b - 1) / k
a2 = (t / t0)**2                      # the factor t^2/t_0^2

g00 = g00
g0r = -sp.Rational(1, 2) * (t / t0) * (2 * r / b)   # the coefficient of dt dr' is 2*g0r
grr = -a2 / b**2                                   # with signature (+,-,-,-)

print("=" * 78)
print("g00) ADM decomposition: gamma_rr, beta^r, N")
print("=" * 78)
gam_rr = -grr                          # spatial metric, positive definite
print("   gamma_rr =", sp.simplify(gam_rr))

# g_{0r} = -gamma_rr beta^r
beta_r = sp.simplify(-g0r / gam_rr)
print("   beta^r   =", sp.simplify(beta_r))

# g_00 = N^2 - gamma_rr (beta^r)^2  =>  N^2 = g_00 + gamma_rr (beta^r)^2
N2 = sp.simplify(g00 + gam_rr * beta_r**2)
print("   N^2      =", sp.simplify(sp.expand(N2)))

print("\n" + "=" * 78)
print("B) N^2 = g00 + r'^2, which is the radicand of eq:nullslope")
print("=" * 78)
print("   N^2            =", sp.simplify(N2))
print("   g00 + r'^2       =", sp.simplify(g00 + r**2))
assert sp.simplify(N2 - (g00 + r**2)) == 0
print("   => EQUAL. The lapse is  N = sqrt(g00 + r'^2) ,  not sqrt(g00) and not g00.")

print("\n" + "=" * 78)
print("C) It agrees with the identity already written in the manuscript")
print("=" * 78)
ident = 1 - (1 - sp.cos(sp.symbols("gamma")))**2 / k
G = sp.symbols("gamma")
# substitute b -> cos(G) directly: sympy does not know that cos(G) > 0 on the domain
N2_ang = sp.simplify(sp.expand(N2).subs(sp.sqrt(1 - k * r**2), sp.cos(G))
                     .subs(r**2, sp.sin(G)**2 / k))
print("   N^2 in the angle =", sp.simplify(N2_ang))
print("   1-(1-cos g)^2/k =", sp.simplify(ident))
assert sp.simplify(N2_ang - ident) == 0
print("   => the ADM lapse is exactly the root that appears in eq:lnzangle.")

print("\n" + "=" * 78)
print("D) Where each one vanishes: g00 and N do NOT vanish at the same place")
print("=" * 78)
gk = sp.acos(1 - k / 2)
print("   g00 = 0  at  gamma_k = arccos(1-k/2)   (definition of gamma_k in the manuscript)")
A_ang = sp.simplify(g00.subs(sp.sqrt(1 - k * r**2), sp.cos(G)).subs(r**2, sp.sin(G)**2 / k))
assert sp.simplify(A_ang.subs(G, gk)) == 0
print("   checked: g00(gamma_k) = 0")
N2_at_gk = sp.simplify(N2_ang.subs(G, gk))
print("   but N^2(gamma_k) =", sp.simplify(N2_at_gk), " = sin^2(gamma_k)/k  (NOT zero)")
assert sp.simplify(N2_at_gk - sp.sin(gk)**2 / k) == 0
for kv in [1, sp.Rational(1, 2), 2]:
    v = float(sp.N(N2_at_gk.subs(k, kv)))
    print("     k = %-4s  N^2(gamma_k) = %.6f" % (kv, v))
    assert v > 0
print("   => at gamma_k what vanishes is g_00, not g00. What is lost is the")
print("      time direction of the CHART, and the manuscript states it that way.")

print("\n" + "=" * 78)
print("E) Notation verdict")
print("=" * 78)
print("   g00 = g_00               <- the manuscript calls this g00: IMPRECISE")
print("   N = sqrt(g00 + r'^2)     <- the true ADM lapse")
print("   sqrt(g00)                <- what appears in 1+z = t_0/(t_e sqrt(A_e))")
print("                             and in U^mu = delta^mu_0/sqrt(g00): it is the NORM of d_t,")
print("                             that is, comoving proper time, not g00.")
print("\nALL CHECKS PASSED.")
