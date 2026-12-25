"""A general theorem: every construction in the corpus enters the jet plane through three numbers.

Build the identification the way all of them are built:

    F(gamma') = W( gamma' * Delta(gamma') ) ,      Delta = Lambda(t(gamma'), gamma')^s ,

with
    Lambda   any smooth projection factor, Lambda(t_0,0) = 1, EVEN in gamma (regularity),
    s        the exponent that ties the radial factor to the temporal one
             (s = 1/2 is symplectic conservation; s = alpha is a distortion class),
    W(u) = u + w_3 u^3 + ...   an envelope, independent of s,
    t(gamma) the model's own past light cone, T = t/t_0 = 1 + T_1 gamma + T_2 gamma^2/2 + ...

Claims tested:
  (1) c_1 is LINEAR in s and carries nothing else;
  (2) varrho is INDEPENDENT of s, and depends only on Lambda's 2-jet and the light cone;
  (3) w_3 enters c_2 additively and only there;
  (4) hence the class is the parabola c_2 = c_1^2/2 + (varrho/2) c_1 + w_3, leading coefficient
      1/2 always, and the whole corpus is three numbers: a scale, a slope, an offset.
"""
import sympy as sp

gam, t, t0, s_, nu, k = sp.symbols("gamma t t_0 s nu k", positive=True)
Lt, Ltt, Lgg, w3 = sp.symbols("Lambda_t Lambda_tt Lambda_gg w_3", real=True)
T1, T2 = sp.symbols("T_1 T_2", real=True)

print("=" * 92)
print("A. the general 2-jet")
print("=" * 92)
# Lambda along the light cone, using Lambda even in gamma so Lambda_{t gamma}(t,0) = 0
L = 1 + (Lt*T1*t0)*gam + (Ltt*(T1*t0)**2 + Lt*T2*t0 + Lgg)*gam**2/2
Delta = sp.series(sp.exp(s_*sp.log(L)), gam, 0, 3).removeO()
F = sp.series((gam*Delta) + w3*(gam*Delta)**3, gam, 0, 4).removeO()
c1h = sp.simplify(F.coeff(gam, 2))
c2h = sp.simplify(sp.expand(F.coeff(gam, 3)))
print(f"  c_1 (angular) = {c1h}")
print(f"  c_2 (angular) = {c2h}")

print()
print("=" * 92)
print("B. the four claims")
print("=" * 92)
# (1) c_1 linear in s
print(f"  (1) d^2 c_1/ds^2 = {sp.simplify(sp.diff(c1h, s_, 2))}   -> c_1 is linear in s")
# (2) varrho independent of s.  From c_2 = c_1^2/2 + (varrho/2) c_1 + w_3:
rho = sp.simplify(sp.expand(2*(c2h - c1h**2/2 - w3)/c1h))
print(f"  (2) varrho = 2(c_2 - c_1^2/2 - w_3)/c_1 = {rho}")
print(f"      d varrho/ds = {sp.simplify(sp.diff(rho, s_))}   -> independent of s")
print(f"      and of w_3:  d varrho/dw_3 = {sp.simplify(sp.diff(rho, w3))}")
# (3) w_3 additive in c_2 only
print(f"  (3) d c_2/d w_3 = {sp.simplify(sp.diff(c2h, w3))},   d c_1/d w_3 = {sp.simplify(sp.diff(c1h, w3))}")
# (4) the parabola, identically
resid = sp.simplify(sp.expand(c2h - (c1h**2/2 + rho*c1h/2 + w3)))
print(f"  (4) c_2 - [c_1^2/2 + (varrho/2) c_1 + w_3] = {resid}   (identically zero)")
assert resid == 0 and sp.simplify(sp.diff(rho, s_)) == 0
print("      [asserted]")

print()
print("=" * 92)
print("C. every known case as an instance")
print("=" * 92)
# light cone of the model, k = 1 (nu = 1):  T = 1 - r' + r'^2, r' = nu sin gamma
rp = nu*sp.sin(gam)
Tex = sp.series(1 - rp + rp**2, gam, 0, 3).removeO()
T1v = sp.diff(Tex, gam).subs(gam, 0)
T2v = sp.diff(Tex, gam, 2).subs(gam, 0)
gk1 = sp.pi/3

def instance(name, Lam_of_t_gam, s_val, w3_val, direct_Delta=None):
    if direct_Delta is not None:                      # a class given as Delta directly
        ser = sp.series(sp.log(direct_Delta), gam, 0, 3).removeO()
        p_, q_ = ser.coeff(gam, 1), 2*ser.coeff(gam, 2)
        rho_g = sp.simplify(q_/p_); c1v = sp.simplify(p_)
    else:
        lt = sp.diff(Lam_of_t_gam, t).subs({t: t0, gam: 0})
        ltt = sp.diff(Lam_of_t_gam, t, 2).subs({t: t0, gam: 0})
        lgg = sp.diff(Lam_of_t_gam, gam, 2).subs({t: t0, gam: 0})
        sub = {Lt: lt, Ltt: ltt, Lgg: lgg, T1: T1v, T2: T2v, s_: s_val, t0: 1, nu: 1}
        c1v = sp.simplify(c1h.subs(sub).subs(w3, w3_val))
        rho_g = sp.simplify(rho.subs(sub))
    c1v = sp.nsimplify(sp.simplify(c1v.subs(nu, 1)))
    rho_v = sp.nsimplify(sp.simplify(sp.sympify(rho_g).subs(nu, 1)))
    c2v = sp.simplify(c1v**2/2 + rho_v*c1v/2 + w3_val)
    # eq:densities with the optical base at k = 1: Omega_m = 4/3 + 4c_2 - 8c_1^2
    Om = sp.simplify(sp.Rational(4, 3) + 4*c2v - 8*c1v**2)
    Or = sp.simplify(6*c1v**2 - c1v - sp.Rational(1, 2) - 3*c2v)
    print(f"  {name:<38}{float(c1v):>10.6f}{float(rho_v*gk1):>10.6f}{float(w3_val):>9.4f}"
          f"{float(c2v):>10.6f}{float(-2*c1v):>10.6f}{float(Om):>10.6f}{float(Or):>10.6f}")
    return c1v, rho_v, Om, Or

print(f"  {'instance':<38}{'c_1':>10}{'varrho':>10}{'w_3':>9}{'c_2':>10}{'q_app':>10}{'Om':>10}{'Or':>10}")
A = sp.Float("0.2830219501")
x = gam/gk1
instance("PRD 2018 (a), alpha = pi/27+1/6", None, None, 0, direct_Delta=(1 - x)**(-A))
instance("PRD 2018 (b), same + arctan envelope", None, None, sp.Rational(-1,12), direct_Delta=(1 - x)**(-A))
instance("PRD 2018 (c), tau artanh envelope", None, None, sp.Float("0.0571010566"), direct_Delta=(1 - x)**(-A))
lam1 = 2/(1 + (t/t0)*sp.cos(gam))
instance("CQG 2023, stereographic, s = 1/2", lam1, sp.Rational(1,2), 0)
lam_h = (1 + sp.Rational(-1,2))/((t/t0)*sp.cos(gam) + sp.Rational(-1,2))
instance("perspective a = -1/2, s = 1/2", lam_h, sp.Rational(1,2), 0)
W3CRIT = -sp.Rational(1, 6) - (2 + 9/sp.pi)**2/216          # optical base, k = 1, varrho = 1
assert abs(float(W3CRIT) + 0.276232) < 1e-6
c1p, rhop, Omp, Orp = instance("power class at its contact point, w_3 crit",
                               None, None, W3CRIT,
                               direct_Delta=(1 - x)**(-(sp.Rational(1, 9) + 1/(2*sp.pi))*gk1))
assert abs(float(rhop*gk1) - 1) < 1e-12                      # the power class has varrho = 1
assert abs(float(Orp)) < 1e-12                                # no attributed radiation
assert abs(float(Omp) - 0.306312) < 1e-6 and abs(float(-2*c1p) + 0.540532) < 1e-6
instance("perspective a = -1/2, s = 1/2, w_3 crit", lam_h, sp.Rational(1,2), W3CRIT)

print()
print("=" * 92)
print("D. the corollaries, all from (c_1, varrho, w_3)")
print("=" * 92)
print("  q_app        = -2 c_1                                    [scale only]")
print("  Omega_m      = 2 - 2k/3 + 4 c_2 - 8 c_1^2                 [all three]")
print("  Omega_r      = 3[l(c_1) - c_2],  l = 2c_1^2 - c_1/3 + (k-2)/6 [all three]")
print("  tangency     = the parabola touches l from below:")
print("                 c_1* = 1/9 + sqrt(k) varrho/(6 gamma_k),  and w_3 is then fixed too")
print("  and the leading coefficient 1/2 is forced by the moment-to-cumulant identity alone,")
print("  never by a group law, an exponential form, or a catalogue of projections.")

print()
print("=" * 92)
print("E. a corollary that closes the third path")
print("=" * 92)
aa = sp.Symbol("a", real=True)
# perspective family:  c_1 = s/(1+a),   varrho_gamma(a) = -a/(1+a)   (at nu = 1)
c1_a = s_/(1 + aa)
rho_a = -aa/(1 + aa)
print(f"  perspective family at k=1:  c_1 = {c1_a},   varrho_gamma = {rho_a}")
print(f"  tangency point:             c_1* = 1/9 + varrho_gamma/6")
eq = sp.Eq(c1_a, sp.Rational(1,9) + rho_a/6)
print(f"\n  demanding the construction SIT at its own tangency point, with the symplectic s = 1/2:")
sol = sp.solve(eq.subs(s_, sp.Rational(1,2)), aa)
print(f"     a = {sol}")
for av in sol:
    c1v = sp.simplify(c1_a.subs({s_: sp.Rational(1,2), aa: av}))
    print(f"     a = {av}  ->  c_1 = {c1v} = {float(c1v):.6f},  q_app = {float(-2*c1v):+.6f}, "
          f"Omega_m = {float(sp.Rational(2,3)*(1-2*c1v)):+.6f}")
print("\n  So within the perspective family the symplectic exponent and the tangency are")
print("  simultaneously satisfiable at exactly one pole, and there c_1 < 0: the universe")
print("  DECELERATES.  The third path, as symplectic + perspective + tangency, is refuted.")
print("  What survives is s free (a distortion class), which is the PRD 2018 reading.")
print()
print(f"  {'and for the record':<40}{'a':>10}{'s':>10}{'c_1':>10}{'varrho':>10}")
for lab, av, sv in [("CQG 2023", 1, sp.Rational(1,2)),
                    ("pole giving the tangency SLOPE", sp.Rational(-1,2), sp.Rational(1,2)),
                    ("pole sitting AT the tangency", -7, sp.Rational(1,2)),
                    ("what would be needed at a = -1/2", sp.Rational(-1,2), sp.Rational(5,36))]:
    c1v = float(sp.N(c1_a.subs({s_: sv, aa: av})))
    rv = float(sp.N(rho_a.subs(aa, av)*sp.pi/3))
    print(f"  {lab:<40}{float(av):>10.4f}{float(sv):>10.4f}{c1v:>10.6f}{rv:>10.6f}")
print()
print("ALL CHECKS PASSED.")
