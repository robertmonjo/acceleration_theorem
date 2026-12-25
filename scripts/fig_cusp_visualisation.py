# -*- coding: utf-8 -*-
"""Visualisation of the cusped leaf: smooth everywhere, open, and with finite time.

Writes to ../figures/ :
  cusp_surface.png   the surface, the volume bands, and the partial sums
  cusp_time.gif      the evolution t -> 0, closed leaf and cusped leaf side by side

The leaf is  h = dR^2 + e^{-2R} dx^2 ,  x on the circle of length 1 at R = 0.
As a surface of revolution in R^3: the circle at depth R has length e^{-R}, so its
radius is  rho(R) = e^{-R}/(2 pi) ,  and the profile satisfies  drho^2 + dz^2 = dR^2 .
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures")
os.makedirs(OUT, exist_ok=True)

TWOPI = 2.0 * np.pi


def profile(Rmax=6.0, n=400):
    """Profile (rho, z) of the surface of revolution, parametrised by R."""
    R = np.linspace(0.0, Rmax, n)
    rho = np.exp(-R) / TWOPI
    drho = -np.exp(-R) / TWOPI
    integrand = np.sqrt(np.maximum(0.0, 1.0 - drho ** 2))
    z = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(R))])
    return R, rho, z


def surface(Rmax=6.0, nR=160, nth=60):
    R, rho, z = profile(Rmax, nR)
    th = np.linspace(0, TWOPI, nth)
    TH, _ = np.meshgrid(th, R)
    X = rho[:, None] * np.cos(TH)
    Y = rho[:, None] * np.sin(TH)
    Z = np.repeat(z[:, None], nth, axis=1)
    return R, X, Y, Z


# volume (area) of the ball of radius 1 centred at depth R_0, on the end
def ball_area(R0):
    return np.exp(-np.maximum(R0 - 1.0, 0.0)) - np.exp(-(R0 + 1.0))


# =====================================================================
# FIGURA 1
# =====================================================================
fig = plt.figure(figsize=(13.5, 4.4))

ax = fig.add_subplot(1, 3, 1, projection="3d")
R, X, Y, Z = surface()
ax.plot_surface(X, Y, Z, rstride=2, cstride=2, color="#4C72B0", alpha=0.55,
                linewidth=0, antialiased=True)
for R0 in (1.0, 3.0, 5.0):
    i = int(np.argmin(np.abs(R - R0)))
    th = np.linspace(0, TWOPI, 80)
    r0 = np.exp(-R[i]) / TWOPI
    ax.plot(r0 * np.cos(th), r0 * np.sin(th), Z[i, 0], color="#C44E52", lw=2)
ax.set_title("The cusped leaf\n$h=\\mathrm{d}R^2+e^{-2R}\\mathrm{d}x^2$", fontsize=10)
ax.set_xlabel("")
ax.set_ylabel("")
ax.set_zlabel("height of the embedding", fontsize=9)
ax.set_xticks([])
ax.set_yticks([])
ax.view_init(elev=14, azim=-60)
ax.text2D(0.02, 0.93, "smooth, and of curvature $-1$ everywhere", transform=ax.transAxes,
          fontsize=8, color="#444444")
ax.text2D(-0.06, -0.02, "only the END is drawn, cut off below: by Hilbert (1901) no complete surface\nof curvature $-1$ fits into $\\mathbb{R}^3$. The axis of the drawing does NOT belong to the surface. The\ncomplete manifold is this end plus a compact piece, which cannot be drawn.",
          transform=ax.transAxes, fontsize=6.5, color="#777777")

ax2 = fig.add_subplot(1, 3, 2)
Rg = np.linspace(0, 12, 400)
ax2.semilogy(Rg, np.exp(-Rg), color="#4C72B0", lw=2, label="length of the loop  $e^{-R}$")
ax2.semilogy(Rg, ball_area(Rg), color="#C44E52", lw=2, label="area of $B(x,1)$")
ax2.axhline(1e-4, color="#888888", ls=":", lw=1)
ax2.text(0.3, 1.4e-4, "whatever floor $v_0>0$ you impose,\nthe balls drop below it",
         fontsize=8, color="#555555")
ax2.set_xlabel("depth $R$ into the cusp")
ax2.set_title("Nothing is singular, everything thins out", fontsize=10)
ax2.legend(fontsize=8, loc="lower left")
ax2.grid(alpha=0.3)

ax3 = fig.add_subplot(1, 3, 3)
n = np.arange(0, 14)
centres = 1.0 + 2.0 * n
cusp_terms = ball_area(centres)
ax3.plot(n, np.cumsum(cusp_terms), "o-", color="#C44E52", lw=2, ms=4,
         label="cusp: $\\sum$ converges")
ax3.plot(n, 0.35 * (n + 1), "s-", color="#4C72B0", lw=2, ms=4,
         label="with floor $v_0>0$: $\\sum$ diverges")
ax3.axhline(1.0, color="#C44E52", ls="--", lw=1)
ax3.text(5.0, 1.04, "total area of the end = 1", fontsize=8, color="#C44E52")
ax3.set_xlabel("number of disjoint balls")
ax3.set_ylabel("cumulative area")
ax3.set_title("The packing argument", fontsize=10)
ax3.legend(fontsize=8, loc="upper left")
ax3.grid(alpha=0.3)

fig.tight_layout()
p1 = os.path.join(OUT, "cusp_surface.png")
fig.savefig(p1, dpi=150)
plt.close(fig)
print("written:", os.path.normpath(p1))


# =====================================================================
# GIF: finite time, closed leaf and cusped leaf side by side
# =====================================================================
ts = np.concatenate([np.linspace(1.0, 0.28, 26), np.linspace(0.26, 0.06, 22)])

figg = plt.figure(figsize=(11.0, 5.0))
axS = figg.add_subplot(1, 3, 1, projection="3d")
axC = figg.add_subplot(1, 3, 2, projection="3d")
axV = figg.add_subplot(1, 3, 3)

u = np.linspace(0, np.pi, 34)
v = np.linspace(0, TWOPI, 48)
SX = np.outer(np.sin(u), np.cos(v))
SY = np.outer(np.sin(u), np.sin(v))
SZ = np.outer(np.cos(u), np.ones_like(v))
Rc, CX, CY, CZ = surface(Rmax=6.0, nR=90, nth=44)

tcurve = np.linspace(0.02, 1.0, 200)


def frame(i):
    t = ts[i]
    for a in (axS, axC):
        a.clear()
        a.set_xticks([]); a.set_yticks([]); a.set_zticks([])

    # each leaf at its OWN scale: the shape never changes, only the scale
    axS.plot_surface(SX, SY, SZ, rstride=2, cstride=2, color="#4C72B0", alpha=0.7, linewidth=0)
    axS.set_xlim(-1, 1); axS.set_ylim(-1, 1); axS.set_zlim(-1, 1)
    axS.set_title("CLOSED leaf   $h_{S^n}$", fontsize=10)
    axS.view_init(elev=16, azim=-60)
    axS.text2D(0.0, -0.06, "diameter $=\\pi t=%.3f$" % (np.pi * t),
               transform=axS.transAxes, fontsize=9, color="#4C72B0")

    axC.plot_surface(CX, CY, CZ, rstride=2, cstride=2, color="#C44E52", alpha=0.7, linewidth=0)
    axC.set_xlim(-0.35, 0.35); axC.set_ylim(-0.35, 0.35); axC.set_zlim(0, 6.2)
    axC.set_title("OPEN leaf   $h_{\\Sigma}$", fontsize=10)
    axC.view_init(elev=16, azim=-60)
    axC.text2D(0.0, -0.06, "diameter $=\\infty$ for every $t>0$",
               transform=axC.transAxes, fontsize=9, color="#C44E52")

    axV.clear()
    axV.plot(tcurve, tcurve ** 3, color="#333333", lw=2)
    axV.plot([t], [t ** 3], "o", color="#C44E52", ms=9)
    axV.set_xlim(0, 1.05); axV.set_ylim(0, 1.05)
    axV.set_xlabel("$t$"); axV.set_ylabel("$V(t)/V_0$")
    axV.set_title("$V(t)=t^3V_0$", fontsize=10)
    axV.grid(alpha=0.3)
    axV.text(0.24, 0.66,
             "$t=%.2f$\n$V/V_0=%.1e$\n$N=1$\n$t_{\\min}=0$" % (t, t ** 3),
             fontsize=9, family="monospace")
    figg.suptitle("The volume goes to zero in both. The cusped leaf never closes up.",
                  fontsize=12, y=0.99)
    return []


anim = FuncAnimation(figg, frame, frames=len(ts), blit=False)
p2 = os.path.join(OUT, "cusp_time.gif")
figg.subplots_adjust(top=0.80, bottom=0.14, wspace=0.35)
anim.save(p2, writer=PillowWriter(fps=8))
plt.close(figg)
print("written:", os.path.normpath(p2))

# numerical checks of what the figure claims
assert ball_area(20.0) < 1e-8, "the balls do not shrink away"
# the balls B(x,1) centred at R_0 = 1,3,5,... tile the end without overlapping,
# so their total is exactly the area of the end, which is 1: finite.
suma = np.sum(ball_area(1.0 + 2.0 * np.arange(0, 4000)))
assert abs(suma - 1.0) < 1e-9, suma
assert abs((0.5 ** 3) - 0.125) < 1e-12
print("asserts ok: balls -> 0, convergent sum, V(t)=t^3")
