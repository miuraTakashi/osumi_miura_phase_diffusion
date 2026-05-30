"""
Figure for phase_diffusion_notes.md — example field phi_i for winding-number discussion.

Uniform twist phi_i = 2*pi*m*i/N (same family as bond-sum definition of q in the notes).
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from paths import FIG_DIR


def wrap_to_pi(a: np.ndarray) -> np.ndarray:
    return (a + np.pi) % (2 * np.pi) - np.pi


def winding_2phi(phi: np.ndarray) -> int:
    d1 = wrap_to_pi(np.roll(phi, -1) - phi)
    d2 = wrap_to_pi(2 * d1)
    return int(np.rint(np.sum(d2) / (2 * np.pi)))


def main() -> None:
    N = 16
    m = 1
    i = np.arange(N, dtype=float)
    phi = 2 * np.pi * m * i / N
    q = winding_2phi(phi)

    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    ax.plot(i, wrap_to_pi(phi), "o-", color="C0", ms=6, lw=1.0)
    ax.axhline(0, color="0.5", lw=0.6)
    ax.set_xlabel(r"site $i$", fontsize=11)
    ax.set_ylabel(r"$\phi_i$ (wrapped to $(-\pi,\pi]$)", fontsize=11)
    ax.set_title(
        rf"Uniform twist: $N={N}$, $\phi_i = 2\pi m i/N$, $m={m}$  (this configuration has $q={q}$ for $2\phi$)",
        fontsize=11,
    )
    ax.grid(True, alpha=0.35)
    fig.tight_layout()
    out = FIG_DIR / "winding_number_definition.png"
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    main()
