"""Genera figuras/0_esquema_sistema.png: esquema de la columna con flujos, condiciones de borde,
fases y condicion inicial, con la misma simbologia de las ecuaciones del modelo."""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch, Circle

GAS, LIQ, CAL, INT = "#1f5fa8", "#c2571a", "#b8860b", "#2e7d32"
GRIS, FONDO = "#444444", "#f4f4f4"

fig = plt.figure(figsize=(14, 9.2))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 14); ax.set_ylim(0, 9.2); ax.axis("off")


def flecha(x0, y0, x1, y1, color, lw=2.2, ms=16, ls="-"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=ms,
                                 color=color, lw=lw, linestyle=ls, shrinkA=0, shrinkB=0))


def caja(x, y, w, h, color, alpha=0.08, lw=1.4):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.12",
                                fc=color, ec=color, alpha=1, lw=lw, fill=False))
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.12",
                                fc=color, ec="none", alpha=alpha))


ax.text(7, 8.95, "Absorción reactiva de CO$_2$ en una columna empacada en contracorriente",
        ha="center", va="center", fontsize=16, weight="bold", color="#222222")

# columna (izquierda)
cx, cy, cw, ch = 2.6, 1.3, 1.8, 6.4
ax.add_patch(Rectangle((cx, cy), cw, ch, fc=FONDO, ec="#222222", lw=2))
# relleno: circulos (monturas)
import numpy as np
rng = np.random.default_rng(3)
for _ in range(70):
    ax.add_patch(Circle((cx + 0.15 + rng.random() * (cw - 0.3), cy + 0.35 + rng.random() * (ch - 0.7)),
                        0.07, fc="#d9d2c5", ec="#a89f8f", lw=0.6))
# flujo de gas (sube) y de liquido (baja) dentro de la columna
flecha(cx + 0.45, cy + 0.4, cx + 0.45, cy + ch - 0.4, GAS, lw=3, ms=20)
flecha(cx + cw - 0.45, cy + ch - 0.4, cx + cw - 0.45, cy + 0.4, LIQ, lw=3, ms=20)
ax.text(cx + 0.45, cy + ch * 0.72, "fase gas", rotation=90, ha="center", va="center", color=GAS, fontsize=11, weight="bold", bbox=dict(fc="white", ec="none", pad=1.5))
ax.text(cx + cw - 0.45, cy + ch * 0.72, "fase líquida", rotation=90, ha="center", va="center", color=LIQ, fontsize=11, weight="bold", bbox=dict(fc="white", ec="none", pad=1.5))

# eje z
flecha(cx - 0.3, cy, cx - 0.3, cy + ch + 0.5, "#222222", lw=1.5, ms=12)
ax.text(cx - 0.3, cy + ch + 0.6, "$z$", ha="center", fontsize=14)
ax.text(cx - 0.42, cy, "$0$", ha="right", va="center", fontsize=12)
ax.text(cx - 0.42, cy + ch, "$Z = 6{,}6$ m", ha="right", va="center", fontsize=11)

# entradas y salidas
flecha(cx + 0.45, cy - 0.75, cx + 0.45, cy, GAS, lw=2.5)                 # gas entra por el fondo
ax.text(cx + 0.3, cy - 0.85, "Gas de combustión", color=GAS, fontsize=10.5, weight="bold", va="top", ha="right")
flecha(cx + 0.45, cy + ch, cx + 0.45, cy + ch + 0.6, GAS, lw=2.5)        # gas sale por el tope
ax.text(cx + 0.6, cy + ch + 0.35, "Gas tratado: $Y(Z,t)$, $T_G(Z,t)$", color=GAS, fontsize=10, ha="left", va="center")
flecha(cx + cw + 1.0, cy + ch - 0.35, cx + cw, cy + ch - 0.35, LIQ, lw=2.5)   # liquido entra arriba
ax.text(cx + cw + 0.1, cy + ch - 0.15, "Solución de MEA", color=LIQ, fontsize=10.5, weight="bold", va="bottom")
flecha(cx + cw - 0.45, cy, cx + cw - 0.45, cy - 0.75, LIQ, lw=2.5)       # liquido sale por el fondo
ax.text(cx + cw - 0.3, cy - 0.85, "Solvente cargado\n$C_B(0,t)$, $T_L(0,t)$", color=LIQ, fontsize=10, ha="left", va="top")

# condiciones de borde (cajas)
caja(0.1, 1.45, 1.95, 1.0, GAS)
ax.text(1.07, 1.95, "Borde $z = 0$\n(entrada del gas)\n$Y = Y_{in} = 0{,}236$\n$T_G = T_{G,in} = 292\\,$K",
        ha="center", va="center", fontsize=9.8, color=GAS)
caja(cx + cw + 0.15, cy + ch - 1.5, 2.35, 1.0, LIQ)
ax.text(cx + cw + 1.32, cy + ch - 1.0, "Borde $z = Z$ (entrada del líquido)\n$C_B = C_{B,in} = 3000\\,$mol/m$^3$\n$T_L = T_{L,in} = 292\\,$K",
        ha="center", va="center", fontsize=9.8, color=LIQ)

# rebanada dz marcada en la columna
ry = cy + 2.2
ax.add_patch(Rectangle((cx, ry), cw, 0.75, fc="none", ec=INT, lw=2, ls="--"))
ax.text(cx - 0.42, ry + 0.37, "$\\Delta z$", ha="right", va="center", color=INT, fontsize=12)
ax.plot([cx + cw, 7.0], [ry + 0.75, 5.2], color=INT, lw=1.2, ls=":")
ax.plot([cx + cw, 7.0], [ry, 2.4], color=INT, lw=1.2, ls=":")

# volumen de control (derecha)
vx, vy, vw, vh = 7.0, 1.55, 6.6, 6.0
ax.add_patch(Rectangle((vx, vy), vw, vh, fc="white", ec=INT, lw=2, ls="--"))
ax.text(vx + vw / 2, vy + vh + 0.15, "Volumen de control: rebanada de altura $\\Delta z$",
        ha="center", va="bottom", fontsize=12, color=INT, weight="bold")
mid = vx + vw / 2
# fases dentro de la rebanada
gx0, gx1 = vx + 0.15, mid - 0.15
lx0, lx1 = mid + 0.15, vx + vw - 0.15
ax.add_patch(Rectangle((gx0, vy + 1.2), gx1 - gx0, vh - 2.4, fc=GAS, alpha=0.08, ec=GAS, lw=1.2))
ax.add_patch(Rectangle((lx0, vy + 1.2), lx1 - lx0, vh - 2.4, fc=LIQ, alpha=0.08, ec=LIQ, lw=1.2))
ax.plot([mid, mid], [vy + 1.2, vy + vh - 1.2], color=INT, lw=2.5)
ax.text(mid, vy + vh - 1.05, "interfase", ha="center", va="bottom", color=INT, fontsize=10)
ax.text((gx0 + gx1) / 2, vy + vh - 1.55, "Gas: $Y,\\ T_G$\n$\\varepsilon_G = \\varepsilon - h_L$",
        ha="center", va="top", fontsize=11, color=GAS)
ax.text((lx0 + lx1) / 2, vy + vh - 1.55, "Líquido: $C_B,\\ T_L$\n$h_L$ (holdup)",
        ha="center", va="top", fontsize=11, color=LIQ)

# flujos convectivos del gas (entra abajo en z, sale arriba en z+dz)
gxa = gx0 + 0.55
flecha(gxa, vy + 0.15, gxa, vy + 1.15, GAS)
ax.text(gxa + 0.12, vy + 0.6, "$G_I\\,Y\\,|_{z}$\n$G\\,c_{p,G}\\,T_G\\,|_{z}$", fontsize=10, color=GAS, va="center")
flecha(gxa, vy + vh - 1.15, gxa, vy + vh - 0.15, GAS)
ax.text(gxa + 0.12, vy + vh - 0.6, "$G_I\\,Y\\,|_{z+\\Delta z}$\n$G\\,c_{p,G}\\,T_G\\,|_{z+\\Delta z}$", fontsize=10, color=GAS, va="center")
# flujos convectivos del liquido (entra arriba, sale abajo)
lxa = lx1 - 0.55
flecha(lxa, vy + vh - 0.15, lxa, vy + vh - 1.15, LIQ)
ax.text(lxa - 0.12, vy + vh - 0.6, "$u_L\\,C_B\\,|_{z+\\Delta z}$\n$u_L\\,\\rho_L c_{p,L}\\,T_L\\,|_{z+\\Delta z}$",
        fontsize=10, color=LIQ, va="center", ha="right")
flecha(lxa, vy + 1.15, lxa, vy + 0.15, LIQ)
ax.text(lxa - 0.12, vy + 0.6, "$u_L\\,C_B\\,|_{z}$\n$u_L\\,\\rho_L c_{p,L}\\,T_L\\,|_{z}$",
        fontsize=10, color=LIQ, va="center", ha="right")

# flujos interfaciales
yA = vy + 3.55
flecha(mid - 1.35, yA, mid + 1.35, yA, INT, lw=3, ms=20)
ax.text(mid, yA + 0.14, "masa: $a_w N_A\\,\\Delta z$", ha="center", va="bottom", fontsize=11, color=INT, weight="bold", bbox=dict(fc="white", ec="none", pad=1.5))
ax.text(mid + 1.45, yA - 0.05, "CO$_2$ + 2 MEA → carbamato\nconsumo: $b\\,a_w N_A\\,\\Delta z$", ha="left", va="center",
        fontsize=9.5, color=LIQ)
yQ = vy + 2.55
flecha(mid - 1.35, yQ, mid + 1.35, yQ, CAL, lw=3, ms=20)
ax.text(mid, yQ + 0.14, "calor: $h_G a_w (T_G - T_L)\\,\\Delta z$", ha="center", va="bottom", fontsize=11, color=CAL, weight="bold", bbox=dict(fc="white", ec="none", pad=1.5))
ax.text(lx0 + 0.95, vy + 1.75, "calor de absorción:\n$(-\\Delta H_{abs})\\,a_w N_A\\,\\Delta z$", ha="center", va="center",
        fontsize=9.5, color=CAL, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=CAL, lw=1))

# condicion inicial y leyenda
caja(7.0, 0.08, 4.3, 1.05, GRIS, alpha=0.06)
ax.text(9.15, 0.6, "Condición inicial ($t = 0$, partida en frío)\n$Y(z,0) = 0$,   $C_B(z,0) = C_{B,in}$\n$T_G(z,0) = T_{G,in}$,   $T_L(z,0) = T_{L,in}$",
        ha="center", va="center", fontsize=9.8, color="#222222")
ley = [(GAS, "gas"), (LIQ, "líquido"), (INT, "transferencia de masa"), (CAL, "energía")]
for k, (c, t) in enumerate(ley):
    yy = 0.95 - k * 0.25
    ax.plot([11.6, 12.0], [yy, yy], color=c, lw=3)
    ax.text(12.1, yy, t, va="center", fontsize=9.5, color=c)

fig.savefig(sys.argv[1], dpi=160, facecolor="white")
