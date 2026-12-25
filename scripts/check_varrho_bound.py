"""The family-free bound on `varrho = g''(0)/g'(0)`, the last free parameter.

Run:  python check_varrho_bound.py
"""
import sympy as sp

c1, k, vr = sp.symbols("c_1 k varrho", real=True)
gk = sp.acos(1 - k/2)
print(__doc__); print("=" * 74)

lam = sp.sqrt(k)*vr/(2*gk)
cs = sp.Rational(1, 9) + lam/3
print()
print("1. THE CONTACT POINT, AS A FUNCTION OF `varrho`")
print(f"   lambda = {lam}")
print(f"   c_1* = 1/9 + lambda/3 = {sp.simplify(cs)}")
print("   an AFFINE bijection: fixing varrho fixes c_1*, and conversely.")

print()
print("2. THE DENSITIES ON THE LOCUS, AND THE BOUND")
Om = sp.Rational(2,3)*(1 - 2*c1)
OL = sp.Rational(1,3) + sp.Rational(4,3)*c1
print(f"   Omega_m = {Om},   Omega_Lambda = {OL}")
hi = sp.solve(sp.Ge(Om, 0), c1); lo = sp.solve(sp.Ge(OL, 0), c1)
print(f"   Omega_m >= 0      =>  {hi}")
print(f"   Omega_Lambda >= 0 =>  {lo}")
assert sp.Ge(Om,0).as_set() == sp.Interval(-sp.oo, sp.Rational(1,2))
assert sp.Ge(OL,0).as_set() == sp.Interval(-sp.Rational(1,4), sp.oo)

hi_v = sp.simplify(sp.solve(sp.Eq(cs, sp.Rational(1,2)), vr)[0])
lo_v = sp.simplify(sp.solve(sp.Eq(cs, -sp.Rational(1,4)), vr)[0])
print()
print(f"   in terms of varrho:   {lo_v}  <=  varrho  <=  {hi_v}")
assert sp.simplify(hi_v - sp.Rational(7,3)*gk/sp.sqrt(k)) == 0
assert sp.simplify(lo_v + sp.Rational(13,6)*gk/sp.sqrt(k)) == 0
print("   that is  -13 gamma_k/(6 sqrt k)  <=  varrho  <=  7 gamma_k/(3 sqrt k)")

print()
print(f"   {'k':>7} {'varrho min':>12} {'varrho max':>12} {'q_app at varrho max':>20}")
print("   " + "-" * 56)
for kv in [1, sp.Rational(3,2), 2, 3, sp.Rational(399,100)]:
    lv, hv = float(lo_v.subs(k, kv)), float(hi_v.subs(k, kv))
    q = float((-2*cs.subs(vr, hi_v)).subs(k, kv))
    print(f"   {float(kv):>7.3f} {lv:>12.4f} {hv:>12.4f} {q:>20.6f}")
    assert abs(q + 1) < 1e-12

print()
print(f"   at k=1 the maximum is 7 gamma_k/(3 sqrt k) = 7 pi/9 = {float(7*sp.pi/9):.9f}")
assert abs(float(hi_v.subs(k,1)) - float(7*sp.pi/9)) < 1e-12

print()
print("3. THE VALUES OF THE KNOWN CLASSES, AND THE OBSERVED ONE")
print(f"   {'':34} {'varrho':>9} {'c_1*':>10} {'q_app':>10} {'in bounds?':>15}")
print("   " + "-" * 82)
rows = [("Delta = (1-x)^(-alpha)", 1),
        ("Delta = exp(alpha x/(1-x))", 2),
        ("value the data ask for", None)]
for nom, v in rows:
    if v is None:
        v = float(sp.solve(sp.Eq(cs.subs(k,1), sp.Rational(107,400)), vr)[0])
    c = float(cs.subs({vr: v, k: 1}))
    ok = float(lo_v.subs(k,1)) <= v <= float(hi_v.subs(k,1))
    print(f"   {nom:34} {float(v):>9.4f} {c:>10.6f} {-2*c:>10.6f} {str(ok):>15}")

print()
print("""=> The geometry does NOT fix `varrho`, but it BOUNDS it, with no data: a distortion
   whose exponent grows too fast at the observer is excluded from the start.
   The upper bound corresponds exactly to q_app = -1, the de Sitter value.""")
print("ALL ASSERTS PASSED")
