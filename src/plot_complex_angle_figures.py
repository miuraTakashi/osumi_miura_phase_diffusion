"""
Figures for phase_diffusion_notes.md:
  - Multiplication of phases: e^{iα} e^{iβ} = e^{i(α+β)}
  - Complex conjugate: conjugate(e^{iφ}) = e^{-iφ} (reflection over real axis)
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch

from paths import FIG_DIR


def setup_axes(ax: plt.Axes, lim: float = 1.25) -> None:
    ax.axhline(0, color="0.45", lw=0.9, zorder=0)
    ax.axvline(0, color="0.45", lw=0.9, zorder=0)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.grid(True, alpha=0.35, ls=":")
    ax.set_xlabel(r"$\mathrm{Re}$", fontsize=11)
    ax.set_ylabel(r"$\mathrm{Im}$", fontsize=11)


def plot_multiplication() -> None:
    alpha = 2 * np.pi / 5
    beta = np.pi / 4
    gsum = alpha + beta

    z1 = np.exp(1j * alpha)
    z2 = np.exp(1j * beta)
    z12 = np.exp(1j * gsum)

    fig, ax = plt.subplots(figsize=(5.8, 5.8))
    theta = np.linspace(0, 2 * np.pi, 360)
    ax.plot(np.cos(theta), np.sin(theta), color="0.4", lw=1.0, ls="--")

    setup_axes(ax)

    def arrow_to(z: complex, color: str, lw: float = 2.0) -> None:
        ax.add_patch(
            FancyArrowPatch(
                (0, 0),
                (z.real, z.imag),
                arrowstyle="-|>",
                mutation_scale=12,
                lw=lw,
                color=color,
                zorder=3,
            )
        )
        ax.plot(z.real, z.imag, "o", color=color, ms=8, zorder=4)

    arrow_to(z1, "C0")
    arrow_to(z2, "C1")
    arrow_to(z12, "C2", lw=2.3)

    # small angle arcs (from +Re)
    def add_arc(th2: float, color: str, rad: float) -> None:
        ax.add_patch(
            Arc(
                (0, 0),
                2 * rad,
                2 * rad,
                angle=0,
                theta1=0,
                theta2=np.degrees(th2),
                color=color,
                lw=1.2,
                zorder=2,
            )
        )

    add_arc(alpha, "C0", 0.22)
    add_arc(beta, "C1", 0.32)
    add_arc(gsum, "C2", 0.42)

    ax.annotate(
        r"$e^{i\alpha}$",
        xy=(z1.real, z1.imag),
        xytext=(z1.real - 0.35, z1.imag + 0.2),
        fontsize=11,
        color="C0",
    )
    ax.annotate(
        r"$e^{i\beta}$",
        xy=(z2.real, z2.imag),
        xytext=(z2.real - 0.15, z2.imag + 0.35),
        fontsize=11,
        color="C1",
    )
    ax.annotate(
        r"$e^{i(\alpha+\beta)}$",
        xy=(z12.real, z12.imag),
        xytext=(z12.real - 0.55, z12.imag - 0.35),
        fontsize=11,
        color="C2",
    )
    ax.set_title(r"$e^{i\alpha}\,e^{i\beta} = e^{i(\alpha+\beta)}$", fontsize=13)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "complex_multiply_angles.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig/complex_multiply_angles.png")


def plot_conjugate() -> None:
    phi = 0.55 * np.pi
    z = np.exp(1j * phi)
    zc = np.conj(z)  # e^{-i phi}

    fig, ax = plt.subplots(figsize=(5.8, 5.8))
    theta = np.linspace(0, 2 * np.pi, 360)
    ax.plot(np.cos(theta), np.sin(theta), color="0.4", lw=1.0, ls=":")

    setup_axes(ax)

    # z and conjugate
    ax.add_patch(
        FancyArrowPatch(
            (0, 0),
            (z.real, z.imag),
            arrowstyle="-|>",
            mutation_scale=12,
            lw=2.0,
            color="C0",
            zorder=3,
        )
    )
    ax.plot(z.real, z.imag, "o", color="C0", ms=9, zorder=4)

    ax.add_patch(
        FancyArrowPatch(
            (0, 0),
            (zc.real, zc.imag),
            arrowstyle="-|>",
            mutation_scale=12,
            lw=2.0,
            color="C3",
            ls="--",
            zorder=3,
        )
    )
    ax.plot(zc.real, zc.imag, "s", color="C3", ms=8, zorder=4)

    # vertical dashed mirror at Re axis (emphasize reflection)
    ax.plot([z.real, z.real], [0, z.imag], color="0.55", lw=1.0, ls="--", zorder=2)
    ax.plot([zc.real, zc.real], [0, zc.imag], color="0.55", lw=1.0, ls="--", zorder=2)

    ax.annotate(
        r"$e^{i\phi}$",
        xy=(z.real, z.imag),
        xytext=(z.real - 0.2, z.imag + 0.22),
        fontsize=12,
        color="C0",
    )
    ax.annotate(
        r"$e^{-i\phi}=\overline{e^{i\phi}}$",
        xy=(zc.real, zc.imag),
        xytext=(zc.real - 0.55, zc.imag - 0.28),
        fontsize=11,
        color="C3",
    )
    ax.annotate(
        "reflect\nacross $\\mathrm{Re}$",
        xy=(0.15, 0.05),
        fontsize=9,
        color="0.35",
    )

    arc_r = 0.35
    ax.add_patch(
        Arc(
            (0, 0),
            2 * arc_r,
            2 * arc_r,
            angle=0,
            theta1=0,
            theta2=np.degrees(phi),
            color="C0",
            lw=1.3,
            zorder=2,
        )
    )
    ax.annotate(
        r"$\phi$",
        xy=(arc_r * np.cos(phi / 2), arc_r * np.sin(phi / 2)),
        fontsize=11,
        color="C0",
    )

    ax.set_title(r"$\overline{e^{i\phi}} = e^{-i\phi}$", fontsize=13)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "complex_conjugate_reflect.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig/complex_conjugate_reflect.png")


if __name__ == "__main__":
    plot_multiplication()
    plot_conjugate()
