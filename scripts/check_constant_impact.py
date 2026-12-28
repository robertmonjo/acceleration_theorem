"""Which published numbers depend on the envelope constant, and which do not.

The envelope contributes  const = k w_3  to eq:fclass, not  k w_3/gamma_k^2, and the same
constant fixes  omega_r = j_base/2 - 1/2 - 3k w_3: (k-2)/2 - 3k w_3 with the optical base D_M of
the theorem, and 1/2 - 3k w_3 with the comoving arc, the base of the PRD 2018, whose published
constants part C(ii) reproduces.  Each published quantity is checked in turn.
"""
import sympy as sp

c1, c2, k, w3, rho = sp.symbols("c_1 c_2 k w_3 varrho", real=True)
gk = sp.acos(1 - k/2)

print("=" * 84)
print("A. the contact point does not involve the constant")
print("=" * 84)
lam = sp.sqrt(k)*rho/(2*gk)
f = c1**2/2 + lam*c1 + sp.Symbol("C")          # generic C: k w_3 or whatever it turns out to be
ell = 2*c1**2 - c1/3 + sp.Rational(1, 6)
# tangency requires f' = ell' at the contact point; this does NOT involve C
eq = sp.Eq(sp.diff(f, c1), sp.diff(ell, c1))
c1star = sp.solve(eq, c1)[0]
print(f"  f'(c_1) = ell'(c_1)  =>  c_1* = {sp.simplify(c1star)}")
print(f"  does it contain C?  {'YES' if sp.Symbol('C') in sp.simplify(c1star).free_symbols else 'NO'}")
assert sp.Symbol("C") not in sp.simplify(c1star).free_symbols
print(f"  and does it match 1/9 + sqrt(k) varrho/(6 gamma_k)? "
      f"{sp.simplify(c1star - (sp.Rational(1,9) + sp.sqrt(k)*rho/(6*gk))) == 0}")

print()
print("=" * 84)
print("B. the numbers that follow, at k = 1 and varrho = 1")
print("=" * 84)
sub = {k: 1, rho: 1}
c1v = sp.N(c1star.subs(sub), 10)
print(f"  c_1*    = {c1v}")
print(f"  q_app   = {sp.N(-2*c1star.subs(sub), 10)}")
print(f"  Omega_m = {sp.N(sp.Rational(2,3)*(1 - 2*c1star.subs(sub)), 10)}")
print("  none of the three contains the constant, so none of them changes.")

print()
print("=" * 84)
print("C. what does change")
print("=" * 84)
print("  (i) the relation between omega_r and the envelope (comoving arc as base, as in the PRD 2018):")
print(f"      with k w_3/gamma_k^2 : omega_r = 1/2 - 3k w_3/gamma_k^2  ->  at k=1, 1/2 - {float(3/(sp.pi/3)**2):.6f} w_3")
print(f"      with k w_3           : omega_r = 1/2 - 3k w_3            ->  at k=1, 1/2 - 3 w_3")
for nm, v in [("identity, w_3 = 0", 0), ("arctan, w_3 = -1/12", sp.Rational(-1, 12)),
              ("critical (arc), w_3 = 0.0571010566", sp.Float("0.0571010566"))]:
    old = sp.Rational(1, 2) - 3*v/(sp.pi/3)**2
    new = sp.Rational(1, 2) - 3*v
    print(f"      {nm:<30} k w_3/gamma_k^2 {float(old):+.6f}   k w_3 {float(new):+.6f}")
print()
print("  (ii) the external check: the values published in PRD 2018 are omega_r = 1/2 and")
print("       (2+k)/4 for w_3 = 0 and -1/12.  With the constant k w_3:")
for nm, v, target in [("w_3 = 0", 0, sp.Rational(1, 2)),
                      ("w_3 = -1/12", sp.Rational(-1, 12), (2 + k)/4)]:
    got = sp.simplify(sp.Rational(1, 2) - 3*k*v)
    print(f"      {nm:<14} gives {got}    expected {sp.simplify(target)}    "
          f"{'MATCHES' if sp.simplify(got - target) == 0 else 'NO'}")
    assert sp.simplify(got - target) == 0
print("       with the other constant they would not match for any k.")
print()
print("  (iii) with the optical base D_M of the theorem, omega_r = (k-2)/2 - 3k w_3; the critical")
print("        envelope is then w_3 = -0.276232 at k = 1, and the contact point is unchanged.")
kq = sp.Symbol("k", positive=True)
varpi = 2 + 3*sp.sqrt(kq)/sp.acos(1 - kq/2)
w3o = ((kq - 2)/6 - varpi**2/216)/kq
assert abs(float(sp.N(w3o.subs(kq, 1))) + 0.276232) < 1e-6
# the double root sits at omega_r = varpi^2/72, with either base
assert sp.simplify(((kq - 2)/2 - 3*kq*w3o) - varpi**2/72) == 0
print()
print("ALL CHECKS PASSED.")
