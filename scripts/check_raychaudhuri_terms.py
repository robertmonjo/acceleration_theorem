# -*- coding: utf-8 -*-
"""The five terms of Raychaudhuri's equation for the observer reconstruction, for every k.

The reconstruction satisfies R_uv U^u U^v = 0 along the comoving congruence. That is the
focusing term, the one place where curvature enters

    dtheta/dtau = -theta^2/3 - sigma_uv sigma^uv + omega_uv omega^uv + div(a) - R_uv U^u U^v .

Whether its vanishing says anything about the expansion depends on the other four, and they
vanish as well. Three of them need no curvature computation:

  theta   |det g| = t^6 w(r,theta)^2 with w independent of t, and g_00 depends on r alone,
          so theta = (1/sqrt|det g|) d_t ( sqrt|det g| / sqrt(g_00) ) = 3/(t sqrt(g_00)).
          Proper time along a comoving line is dtau = sqrt(g_00) dt with g_00 constant along
          it, so tau = t sqrt(g_00), theta = 3/tau and dtheta/dtau = -theta^2/3.

  omega   U_u dx^u has only dt and dr components, so U ^ dU lies in dt ^ dr ^ (dt or dr) and
          vanishes: the congruence is hypersurface-orthogonal by Frobenius, with nothing
          computed at all.

  sigma   with a^u = 0 and omega = 0 the tensor grad_v U_u is purely spatial and equals
          sigma_uv + (theta/3) h_uv, so sigma_uv sigma^uv = B^u_v B^v_u - theta^2/3, a sum of
          sixteen terms rather than a contraction against two projectors.

Only a^u = 0 needs Christoffel symbols, and only the sixteen Gamma^i_{j0}, since U has one
component. The focusing term itself is not recomputed here: check_ricci_base.py builds the
Ricci tensor of the same metric and checks it.

Everything is symbolic in k. Nothing is sampled.

Signature (+,-,-,-), so that g_uv U^u U^v = +1 for the unit timelike tangent.
"""
import sympy as sp

t, r, th, ph = sp.symbols("t r theta varphi", positive=True)
k = sp.Symbol("k", positive=True)
X = [t, r, th, ph]


def simp(e):
    return sp.simplify(sp.together(sp.expand(e)))


b = sp.sqrt(1 - k * r**2)
g00 = 1 + 2 * (b - 1) / k

g = sp.zeros(4, 4)
g[0, 0] = g00
g[0, 1] = g[1, 0] = -t * r / b                # the cross term is -2 t r/b dt dr, at t_0 = 1
g[1, 1] = -t**2 / b**2
g[2, 2] = -t**2 * r**2
g[3, 3] = -t**2 * r**2 * sp.sin(th)**2
ginv = g.inv()

print("=" * 78)
print("0. the metric and the comoving congruence")
print("=" * 78)
det = simp(g.det())
print("   det g                  =", det)
tdep = simp(det / det.subs(t, 1))
print("   its t-dependence       =", tdep)
assert tdep == t**6, tdep
assert sp.diff(g00, t) == 0
print("   g_00 is independent of t")

U = [1 / sp.sqrt(g00), 0, 0, 0]
assert simp(sum(g[i, j] * U[i] * U[j] for i in range(4) for j in range(4))) == 1
Ul = [simp(sum(g[i, j] * U[j] for j in range(4))) for i in range(4)]
print("   U_u                    =", [sp.nsimplify(x) for x in Ul])

print()
print("=" * 78)
print("1. the expansion and its rate, from the determinant alone")
print("=" * 78)
sq = sp.sqrt(-det)
theta = simp(sp.diff(sq / sp.sqrt(g00), t) / sq)
print("   theta                  =", theta)
assert simp(theta - 3 / (t * sp.sqrt(g00))) == 0
print("   equals 3/(t sqrt g_00) : True")
dtheta = simp(sp.diff(theta, t) / sp.sqrt(g00))      # dtau = sqrt(g_00) dt
print("   dtheta/dtau            =", dtheta)
assert simp(dtheta + theta**2 / 3) == 0
print("   equals -theta^2/3      : True, for every k")

print()
print("=" * 78)
print("2. the vorticity, by Frobenius and with no computation")
print("=" * 78)
assert Ul[2] == 0 and Ul[3] == 0
print("   U_u has only dt and dr components, so U ^ dU = 0 and omega_uv = 0")

print()
print("=" * 78)
print("3. the four-acceleration and the shear")
print("=" * 78)
# Only Gamma^i_{j0} is needed: U has a single component, so
# B^i_j = grad_j U^i = d_j U^i + Gamma^i_{jd} U^d = d_j U^i + Gamma^i_{j0} U^0.
Gam0 = [[simp(sum(ginv[i, d] * (sp.diff(g[d, j], X[0]) + sp.diff(g[d, 0], X[j])
                                - sp.diff(g[j, 0], X[d])) for d in range(4)) / 2)
         for j in range(4)] for i in range(4)]
B = [[simp(sp.diff(U[i], X[j]) + Gam0[i][j] * U[0]) for j in range(4)] for i in range(4)]

trace = simp(sum(B[i][i] for i in range(4)))
assert simp(trace - theta) == 0, trace
print("   trace of B^u_v reproduces theta : True")

acc = [simp(sum(U[j] * B[i][j] for j in range(4))) for i in range(4)]
print("   a^u                    =", [sp.nsimplify(x) for x in acc])
assert all(x == 0 for x in acc), acc
print("   the comoving worldlines are geodesics of the reconstruction")

BB = simp(sum(B[i][j] * B[j][i] for i in range(4) for j in range(4)))
sig2 = simp(BB - theta**2 / 3)
print("   B^u_v B^v_u            =", BB)
print("   sigma_uv sigma^uv      =", sig2)
assert sig2 == 0, sig2
print("   no shear either")

print()
print("=" * 78)
print("4. the focusing term")
print("=" * 78)
print("   R_uv U^u U^v = 0 identically is verified by check_ricci_base.py, which builds")
print("   the Ricci tensor of the same metric; it is not recomputed here.")

print()
print("=" * 78)
print("CONCLUSION")
print("=" * 78)
print("   For every k, the comoving congruence is geodesic, shear-free and irrotational,")
print("   and curvature supplies no focusing. Raychaudhuri reduces to")
print("   dtheta/dtau = -theta^2/3, whose solution is theta = 3/tau: the expansion neither")
print("   slows nor quickens, which is q_base = 0 read off the congruence instead of off")
print("   the distance two-jet.")
print()
print("   Two readings it does not support. It does not say theta is constant, since")
print("   dtheta/dtau = -theta^2/3 is not zero; and it does not make the reconstruction a")
print("   Friedmann spacetime, since the Weyl tensor is non-zero away from the observer.")
print()
print("ALL CHECKS PASSED.")
