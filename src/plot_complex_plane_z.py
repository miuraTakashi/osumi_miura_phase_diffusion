"""
Figure for phase_diffusion_notes.md — complex plane and z = r e^{iφ}.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Arc

from paths import FIG_DIR

# Example: z = r e^{iφ} with r < 1 (inside) and on unit circle reference
phi = np.pi / 4
r = 0.72
z = r * np.exp(1j * phi)
x, y = z.real, z.imag

fig, ax = plt.subplots(figsize=(6.2, 6.2))

theta = np.linspace(0, 2 * np.pi, 400)
ax.plot(
    np.cos(theta),
    np.sin(theta),
    color="0.35",
    lw=1.2,
    ls="--",
    label=r"unit circle $|z|=1$",
)

ax.axhline(0, color="0.5", lw=0.8, zorder=0)
ax.axvline(0, color="0.5", lw=0.8, zorder=0)

# Vector 0 -> z
arrow = FancyArrowPatch(
    (0, 0),
    (x, y),
    arrowstyle="-|>",
    mutation_scale=14,
    lw=2.0,
    color="C0",
    zorder=3,
)
ax.add_patch(arrow)

# Point z
ax.plot(x, y, "o", color="C0", ms=10, zorder=4)

# Arc for phi (from real axis)
arc_r = 0.28
arc = Arc(
    (0, 0),
    2 * arc_r,
    2 * arc_r,
    angle=0,
    theta1=0,
    theta2=np.degrees(phi),
    color="C3",
    lw=1.5,
    zorder=2,
)
ax.add_patch(arc)
ax.annotate(
    r"$\phi$",
    xy=(arc_r * np.cos(phi / 2) * 0.95, arc_r * np.sin(phi / 2) * 0.95),
    fontsize=13,
    color="C3",
)

ax.annotate(
    r"$z = re^{i\phi}$",
    xy=(x, y),
    xytext=(x + 0.22, y + 0.12),
    fontsize=14,
    color="C0",
    arrowprops=dict(arrowstyle="-", color="C0", lw=0.8),
)

ax.annotate(
    r"$r$",
    xy=(x / 2, y / 2),
    xytext=(x / 2 - 0.12, y / 2 + 0.08),
    fontsize=12,
    color="0.25",
)

ax.set_xlabel(r"$\mathrm{Re}\,z = x$", fontsize=12)
ax.set_ylabel(r"$\mathrm{Im}\,z = y$", fontsize=12)
ax.set_title(r"Complex plane: $z = x + iy = re^{i\phi}$", fontsize=13)
ax.set_aspect("equal", adjustable="box")
ax.set_xlim(-1.15, 1.15)
ax.set_ylim(-1.15, 1.15)
ax.grid(True, alpha=0.35, ls=":")
ax.legend(loc="upper left", fontsize=9)

fig.tight_layout()
out = FIG_DIR / "complex_plane_z.png"
fig.savefig(out, dpi=160, bbox_inches="tight")
print(f"Saved {out}")
