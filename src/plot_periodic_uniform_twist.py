"""
Figure for phase_diffusion_notes.md — uniform twist stationary state on a periodic ring.

phi_i = phi_0 + delta * i,  delta = 2*pi*m/N  =>  d(phi)/dt = 0 for the model RHS.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from paths import FIG_DIR


def wrap_to_pi(a: np.ndarray) -> np.ndarray:
    return (a + np.pi) % (2 * np.pi) - np.pi


def main() -> None:
    N = 40
    m = 2
    phi0 = np.pi / 6
    delta = 2 * np.pi * m / N
    i = np.arange(N, dtype=float)
    phi = phi0 + delta * i
    phi_wrapped = wrap_to_pi(phi)
    z = np.exp(1j * phi)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 4.2))

    # Left: wrapped phase vs site (sawtooth on ring)
    ax1.plot(i, phi_wrapped, "o-", color="C0", ms=4, lw=1.0)
    ax1.axhline(0, color="0.5", lw=0.6)
    ax1.set_xlabel(r"site $i$", fontsize=11)
    ax1.set_ylabel(r"$\phi_i$ (wrapped to $(-\pi,\pi]$)", fontsize=11)
    ax1.set_title(
        rf"uniform twist: $\phi_i=\phi_0+\delta i$,  $\delta=2\pi m/N$,  $m={m}$, $N={N}$",
        fontsize=11,
    )
    ax1.grid(True, alpha=0.35)
    ax1.text(
        0.02,
        0.98,
        rf"$\delta={delta:.3f}$",
        transform=ax1.transAxes,
        va="top",
        fontsize=10,
        family="monospace",
    )

    # Right: exp(i phi_i) on unit circle
    th = np.linspace(0, 2 * np.pi, 400)
    ax2.plot(np.cos(th), np.sin(th), color="0.45", lw=1.0, ls="--")
    ax2.plot(z.real, z.imag, "o-", color="C1", ms=4, lw=0.9)
    ax2.plot([z.real[-1], z.real[0]], [z.imag[-1], z.imag[0]], color="C1", lw=0.9, ls=":")
    ax2.axhline(0, color="0.5", lw=0.6)
    ax2.axvline(0, color="0.5", lw=0.6)
    ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlim(-1.15, 1.15)
    ax2.set_ylim(-1.15, 1.15)
    ax2.set_xlabel(r"$\mathrm{Re}\,e^{i\phi_i}$", fontsize=11)
    ax2.set_ylabel(r"$\mathrm{Im}\,e^{i\phi_i}$", fontsize=11)
    ax2.set_title(r"$e^{i\phi_i}$ on the unit circle (periodic chain)", fontsize=11)
    ax2.grid(True, alpha=0.35)

    fig.suptitle(
        r"Stationary state on periodic boundary: $\sin(2\delta)+\sin(-2\delta)=0$",
        fontsize=12,
        y=1.02,
    )
    fig.tight_layout()
    out = FIG_DIR / "periodic_uniform_twist_stationary.png"
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    main()
