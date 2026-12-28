# -*- coding: utf-8 -*-
"""A projection factor monotone along the cone gives acceleration at every finite distance.

Assume:  Delta monotone along the cone,  Delta(t_0,0) = 1,  alpha > 0,
         envelope  cal_F(u) = u + w_3 u^3 + ...

Hence  Delta >= 1,  and  u = gamma' Delta^alpha >= gamma'.
If the envelope does not contract,  F(d) >= d,  and the SECANT

    q_sec(D) := -2 (F(D) - D) / D^2  <= 0   for EVERY D,

with strict inequality wherever Delta > 1. No condition is placed on the observer.
Definition def:projfactor assumes nothing about the growth of Delta: monotonicity is the extra
hypothesis of this finite-distance statement.
"""
import numpy as np

gk = np.pi / 3.0


def q_sec(F, D):
    return -2.0 * (F(D) - D) / D ** 2


def make_F(Delta, alpha, w3):
    def env(u):
        if w3 == 0.0:
            return u
        if w3 > 0.0:
            us = np.sqrt(1.0 / (3.0 * w3))
            return us * np.arctanh(np.clip(u / us, -1 + 1e-15, 1 - 1e-15))
        u0 = np.sqrt(-1.0 / (3.0 * w3))
        return u0 * np.arctan(u / u0)
    return lambda d: env(d * Delta(d) ** alpha)


# NOTE: (F(D)-D)/D^2 suffers catastrophic cancellation for very small D.
# In the quartic case F(D)-D = D^5/gamma_k^4, which at D=1e-4 is 1e-20 and is lost
# in the double-precision subtraction. The window starts at 1e-2, and the analytic
# jet below covers the behaviour as D -> 0 with no subtraction at all.
D = np.linspace(1e-2, 0.95 * gk, 300)

# Four monotone Delta, all with Delta(0) = 1, and with very different Delta'(0)
FAM = {
    "pole at the edge, alpha=1 (c_1>0)": lambda g: (1.0 - g / gk) ** -1.0,
    "perspective on a fixed-t slice  ": lambda g: 2.0 / (1.0 + np.cos(g)),
    "EVEN 1/(1-ghat^2)       (c_1=0)": lambda g: 1.0 / (1.0 - (g / gk) ** 2),
    "EVEN quartic            (c_1=0)": lambda g: 1.0 + (g / gk) ** 4,
}

print("=" * 76)
print("A) Envelope that does NOT contract (w_3 >= 0): the secant is always negative")
print("=" * 76)
print("  %-34s %9s %10s %10s" % ("Delta monotone", "c_1", "q_sec(gk/4)", "min q_sec"))
for nom, Dl in FAM.items():
    for w3 in [0.0, 1.0 / 12.0]:
        F = make_F(Dl, 1.0, w3)
        c1 = (F(1e-6) - 1e-6) / 1e-12
        q = q_sec(F, D)
        tag = "" if w3 == 0 else "  [w3=+1/12]"
        print("  %-34s %9.4f %+10.5f %+10.5f%s"
              % (nom, c1, q_sec(F, np.array([gk / 4]))[0], q.max(), tag))
        assert np.all(q < 0), "%s with w3=%s" % (nom, w3)
print("  => ALL negative at every distance, whether c_1 = 0 or c_1 > 0.")
print("")
print("  And near zero, analytically, with no numerical subtraction:")
print("    Delta = 1 + C g^n  =>  F(D) - D = C D^(n+1)/gamma_k^n + w_3 D^3")
print("    so q_sec(D) = -2(C D^(n-1)/gamma_k^n + w_3 D) < 0 for every D > 0")
print("    when C > 0 and w_3 >= 0, for any n. The case n = 1 is c_1 > 0;")
print("    n = 2 and n = 4 have c_1 = 0, and the inequality is unchanged.")

print("\n" + "=" * 76)
print("B) The only gap: an envelope that contracts enough (w_3 << 0, arctan type)")
print("=" * 76)
Dl = FAM["EVEN 1/(1-ghat^2)       (c_1=0)"]
print("  Delta even, alpha = 1. Turning condition of the cubic jet: w_3 = -alpha/gamma_k^2")
print("  theoretical threshold = %+.6f  (u_0 = %.4f)"
      % (-1.0 / gk ** 2, np.sqrt(gk ** 2 / 3.0)))
for w3 in [0.0, -1.0 / 12.0, -0.5, -0.91, -0.92, -1.5]:
    F = make_F(Dl, 1.0, w3)
    q = q_sec(F, D)
    near = q_sec(F, np.array([0.02]))[0]
    print("    w_3 = %+7.4f : q_sec(0.02) = %+9.5f ,  min_D q_sec = %+9.5f   %s"
          % (w3, near, q.max(), "acc. everywhere" if q.max() < 0 else "sign flips"))
assert q_sec(make_F(Dl, 1.0, -1.5), np.array([0.02]))[0] > 0
print("  => the sign is decided by c_2 = alpha/gamma_k^2 + w_3 when c_1 = 0,")
print("     all that is needed is that the envelope not contract more than Delta expands.")

print("\n" + "=" * 76)
print("C) Monotonicity that is NOT strict: the flat counterexample")
print("=" * 76)


def Dflat(g, a=0.5):
    g = np.atleast_1d(np.asarray(g, float))
    out = np.ones_like(g)
    m = g > a
    out[m] = 1.0 + np.exp(-1.0 / (g[m] - a))
    return out


F = make_F(Dflat, 1.0, 0.0)
q = q_sec(F, D)
print("  Delta = 1 exactly on [0, 0.5] : q_sec = 0 there, and < 0 beyond it.")
print("    q_sec(0.25) = %+.6f ,  q_sec(0.9) = %+.6f" % (q_sec(F, np.array([0.25]))[0],
                                                         q_sec(F, np.array([0.9]))[0]))
assert abs(q_sec(F, np.array([0.25]))[0]) < 1e-12 and q_sec(F, np.array([0.9]))[0] < 0
print("  => monotone (not strict) gives q_sec <= 0; STRICTLY monotone gives < 0.")
print("     That is the only extra hypothesis, and it is the natural one for a projection.")

print("\n" + "=" * 76)
print("D) The limit z -> infinity with an arctan envelope: exact saturation")
print("=" * 76)
for w3 in [-1.0 / 12.0, -1.0 / 3.0, -1.0 / 27.0]:
    u0 = np.sqrt(-1.0 / (3.0 * w3))
    print("  w_3 = %+8.5f -> u_0 = %.6f , F(inf) = u_0 pi/2 = %.6f %s"
          % (w3, u0, u0 * np.pi / 2, "= pi EXACTLY" if abs(u0 - 2) < 1e-12 else ""))
print("  The pi of the w_3 = -1/12 case comes from u_0 = 2, not from a cosmic coincidence.")
print("\nALL CHECKS PASSED.")
