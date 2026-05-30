"""
Figure for phase_diffusion_notes.md — initial winding q distribution ~ exp(-C q^2 / N).

Empirical P(q) from random uniform phi on the ring; compare to Gaussian shape;
show std(q) ~ sqrt(N).
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from paths import FIG_DIR


def wrap_to_pi(a: np.ndarray) -> np.ndarray:
    return (a + np.pi) % (2 * np.pi) - np.pi


def winding_2phi_batch(phi: np.ndarray) -> np.ndarray:
    """phi shape (trials, N) -> integer q per trial."""
    d1 = wrap_to_pi(np.roll(phi, -1, axis=-1) - phi)
    d2 = wrap_to_pi(2 * d1)
    return np.rint(np.sum(d2, axis=-1) / (2 * np.pi)).astype(np.int64)


def main() -> None:
    rng = np.random.default_rng(7)

    # --- Left: empirical P(q) for one N with Gaussian overlay (same functional form as notes) ---
    N_hist = 140
    trials_hist = 25_000
    phi = rng.uniform(0.0, 2 * np.pi, size=(trials_hist, N_hist))
    q_samples = winding_2phi_batch(phi)
    q_min, q_max = int(q_samples.min()), int(q_samples.max())
    edges = np.arange(q_min - 0.5, q_max + 1.5, 1.0)
    counts, _ = np.histogram(q_samples, bins=edges)
    centers = np.arange(q_min, q_max + 1)
    P_emp = counts / trials_hist

    # Overlay ~ exp(-C q^2 / N): match continuous approx Var(q) ~ N/(2C) => C ~ N/(2 Var)
    var_q = float(np.var(q_samples))
    C_fit = float(N_hist / (2 * max(var_q, 1e-6)))
    C_fit = float(np.clip(C_fit, 0.15, 8.0))

    Z = Z_discrete_gaussian(N_hist, C_fit, q_span=40)
    P_theory = np.exp(-C_fit * (centers**2) / N_hist) / Z

    # --- Right: std(q) vs sqrt(N) ---
    Ns = np.unique(np.rint(np.geomspace(35, 2200, num=12)).astype(int))
    stds = []
    trials_std = 4000
    for n in Ns:
        ph = rng.uniform(0, 2 * np.pi, size=(trials_std, n))
        qv = winding_2phi_batch(ph)
        stds.append(float(np.std(qv)))
    stds = np.array(stds)
    sqrtN = np.sqrt(Ns.astype(float))
    # linear fit std ~ k * sqrt(N)
    k, _ = np.polyfit(sqrtN, stds, 1)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))

    w = 0.35
    ax1.bar(centers - w / 2, P_emp, width=w, color="C0", alpha=0.85, label="MC empirical")
    ax1.plot(centers, P_theory, "o--", color="C3", ms=4, lw=1.0, label=rf"$\propto \exp(-Cq^2/N)$, $C\approx{C_fit:.2f}$")
    ax1.set_xlabel(r"winding $q$ (of $2\phi$)", fontsize=11)
    ax1.set_ylabel(r"probability", fontsize=11)
    ax1.set_title(rf"Initial $q$ from uniform random $\phi$, $N={N_hist}$, trials={trials_hist}", fontsize=10)
    ax1.legend(loc="upper right", fontsize=8)
    ax1.grid(True, axis="y", alpha=0.35)

    ax2.plot(sqrtN, stds, "o-", color="C1", ms=6, lw=1.0, label=r"$\mathrm{std}(q)$ from MC")
    ax2.plot(sqrtN, k * sqrtN, "--", color="0.35", lw=1.2, label=rf"fit $\propto \sqrt{{N}}$ ($k={k:.3f}$)")
    ax2.set_xlabel(r"$\sqrt{N}$", fontsize=11)
    ax2.set_ylabel(r"$\mathrm{std}(q)$", fontsize=11)
    ax2.set_title(r"Width grows $\sim\sqrt{N}$ (same random-$\phi$ model)", fontsize=10)
    ax2.legend(loc="upper left", fontsize=8)
    ax2.grid(True, alpha=0.35)

    fig.suptitle(
        r"Initial winding distribution: Gaussian-like peak at $q=0$, width $\sigma_q\sim\sqrt{N}$",
        fontsize=12,
        y=1.02,
    )
    fig.tight_layout()
    out = FIG_DIR / "initial_winding_distribution_approx.png"
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}  (C_fit={C_fit:.3f}, k={k:.4f})")


def Z_discrete_gaussian(N: int, C: float, q_span: int) -> float:
    """Normalize sum_{q=-Q}^{Q} exp(-C q^2 / N) for large enough Q."""
    q = np.arange(-q_span, q_span + 1, dtype=float)
    return float(np.sum(np.exp(-C * (q**2) / N)))


if __name__ == "__main__":
    main()
