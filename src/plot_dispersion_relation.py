"""Plot the dispersion relation for the 1D phase diffusion model."""

import numpy as np
import matplotlib.pyplot as plt

from paths import FIG_DIR


def sigma(k, delta, a=1.0):
    """Growth rate sigma(k) = -8 a cos(2 delta) sin^2(k/2)."""
    return -8.0 * a * np.cos(2.0 * delta) * np.sin(k / 2.0) ** 2


def main():
    a = 1.0
    k = np.linspace(-np.pi, np.pi, 800)
    cases = [
        (np.pi / 8, r"stable: $\delta=\pi/8$"),
        (np.pi / 4, r"marginal: $\delta=\pi/4$"),
        (3 * np.pi / 8, r"unstable: $\delta=3\pi/8$"),
    ]

    fig, ax = plt.subplots(figsize=(7.0, 4.5), constrained_layout=True)

    for delta, label in cases:
        ax.plot(k, sigma(k, delta, a), linewidth=2.0, label=label)

    ax.axhline(0.0, color="black", linewidth=1.0, linestyle="--")
    ax.set_xlabel(r"wave number $k$")
    ax.set_ylabel(r"growth rate $\sigma(k)$")
    ax.set_title(
        r"Dispersion relation: "
        r"$\sigma(k)=-8A\cos(2\delta)\sin^2(k/2)$"
    )
    ax.set_xlim(-np.pi, np.pi)
    ax.set_xticks(
        [-np.pi, -np.pi / 2, 0.0, np.pi / 2, np.pi],
        [r"$-\pi$", r"$-\pi/2$", r"$0$", r"$\pi/2$", r"$\pi$"],
    )
    ax.grid(True, alpha=0.3)
    ax.legend(frameon=True)

    fig.savefig(FIG_DIR / "dispersion_relation.png", dpi=200)


if __name__ == "__main__":
    main()
