"""
Figure for phase_diffusion_notes.md — nematic coupling sin(2 Delta phi).

phi_i ~ 0 and phi_j ~ pi: opposite polar arrows, same director (e^{i 2phi}).
Raw phi_j - phi_i ~ pi but sin(2(phi_j - phi_i)) ~ 0.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

from paths import FIG_DIR

PHI_I = 0.0
PHI_J = np.pi
DELTA_RAW = PHI_J - PHI_I  # exactly pi
DELTA_2 = 2 * DELTA_RAW


def main() -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.8))

    # --- (a) polar arrows vs nematic director e^{i 2 phi} ---
    ax = axes[0]
    theta = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(theta), np.sin(theta), color="0.35", lw=1.2, ls="--", zorder=0)
    ax.axhline(0, color="0.5", lw=0.7)
    ax.axvline(0, color="0.5", lw=0.7)

    for phi, label, color, xy_off in [
        (PHI_I, r"$\phi_i \simeq 0$", "C0", (0.15, -0.55)),
        (PHI_J, r"$\phi_j \simeq \pi$", "C3", (-0.95, 0.05)),
    ]:
        x, y = np.cos(phi), np.sin(phi)
        ax.add_patch(
            FancyArrowPatch(
                (0, 0),
                (x, y),
                arrowstyle="-|>",
                mutation_scale=12,
                lw=1.8,
                color=color,
                zorder=3,
            )
        )
        ax.plot(x, y, "o", color=color, ms=7, zorder=4)
        ax.annotate(label, xy=(x, y), xytext=xy_off, fontsize=11, color=color)

    z = np.exp(1j * 2 * PHI_I)
    ax.plot(z.real, z.imag, "D", color="C2", ms=11, zorder=5, label=r"$e^{i(2\phi_i)}=e^{i(2\phi_j)}$")
    ax.annotate(
        r"same $e^{i(2\phi)}$\n(nematic director)",
        xy=(z.real, z.imag),
        xytext=(0.35, 0.72),
        fontsize=10,
        color="C2",
        arrowprops=dict(arrowstyle="->", color="C2", lw=1.0),
    )

    ax.set_aspect("equal")
    ax.set_xlim(-1.35, 1.45)
    ax.set_ylim(-1.25, 1.25)
    ax.set_xlabel(r"Re $e^{i\phi}$ (polar arrow)")
    ax.set_ylabel(r"Im $e^{i\phi}$")
    ax.set_title(
        r"(a) $\phi_j \simeq \phi_i + \pi$: opposite arrows, same nematic director",
        fontsize=10.5,
    )
    ax.legend(loc="lower left", fontsize=9, framealpha=0.92)
    ax.grid(True, alpha=0.25)

    # --- (b) sin(2 d) with tangent 2d; at d=pi raw Delta phi vs zero coupling ---
    ax = axes[1]
    d = np.linspace(-0.05 * np.pi, 2.12 * np.pi, 500)
    ax.plot(d, np.sin(2 * d), color="C2", lw=2.0, label=r"$\sin(2(\phi_j-\phi_i))$")
    ax.axhline(0, color="0.45", lw=0.8, zorder=0)

    # Tangent at origin: sin(2d) ~ 2d for small |d|
    d_tan = np.linspace(0, 0.55 * np.pi, 2)
    ax.plot(
        d_tan,
        2 * d_tan,
        ls="--",
        color="C3",
        lw=1.2,
        label=r"$\sin(2\Delta\phi)\simeq 2(\phi_j-\phi_i)$ (small $|\Delta\phi|$)",
    )

    y_sin = float(np.sin(DELTA_2))
    ax.plot(
        [DELTA_RAW, DELTA_RAW],
        [y_sin, DELTA_RAW],
        ls="--",
        color="C3",
        lw=1.2,
        label=r"raw $\phi_j-\phi_i$ at $\Delta\phi=\pi$",
    )

    ax.plot(DELTA_RAW, y_sin, "o", color="C2", ms=10, zorder=5)
    ax.plot(DELTA_RAW, DELTA_RAW, "s", color="C3", ms=8, zorder=5)

    leg = ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.14),
        ncol=1,
        fontsize=8.5,
        framealpha=0.95,
        borderaxespad=0.0,
    )
    leg.set_zorder(10)

    ax.annotate(
        r"raw $\phi_j-\phi_i = \pi$",
        xy=(DELTA_RAW, DELTA_RAW),
        xytext=(0.52 * np.pi, 3.05),
        fontsize=10,
        color="C3",
        ha="center",
        zorder=6,
        arrowprops=dict(arrowstyle="->", color="C3", lw=1.1, shrinkA=3, shrinkB=3),
    )
    ax.annotate(
        r"$\sin(2(\phi_j-\phi_i)) = 0$",
        xy=(DELTA_RAW, y_sin),
        xytext=(0.52 * np.pi, -0.55),
        fontsize=10,
        color="C2",
        ha="center",
        zorder=6,
        arrowprops=dict(arrowstyle="->", color="C2", lw=1.1, shrinkA=3, shrinkB=3),
    )

    ax.set_xlabel(r"$\phi_j - \phi_i$ (radians)")
    ax.set_ylabel(r"value")
    ax.set_title(
        r"(b) At $\phi_j-\phi_i=\pi$: raw difference is large, nematic coupling is zero",
        fontsize=10.5,
    )
    ax.set_xlim(-0.05 * np.pi, 2.12 * np.pi)
    ax.set_ylim(-1.15, 3.45)
    ax.set_xticks([0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi])
    ax.set_xticklabels([r"$0$", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
    ax.grid(True, alpha=0.3)

    fig.suptitle(
        r"Nematic coupling: $\phi \equiv \phi + \pi$, use $\sin(2(\phi_j-\phi_i))$",
        fontsize=12,
        y=1.02,
    )
    fig.subplots_adjust(bottom=0.22, wspace=0.28)
    out = FIG_DIR / "angle_periodicity_cut.png"
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    main()
