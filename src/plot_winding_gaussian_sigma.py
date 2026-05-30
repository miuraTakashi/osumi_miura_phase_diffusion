"""
Figure for phase_diffusion_notes.md — Gaussian approximation to initial W
and standard deviation sigma_q (single panel).

Shows: symmetric P(W), <W>~0, typical scale |W|~sigma_W.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from paths import FIG_DIR


def wrap_to_pi(a: np.ndarray) -> np.ndarray:
    return (a + np.pi) % (2 * np.pi) - np.pi


def winding_2phi_batch(phi: np.ndarray) -> np.ndarray:
    d1 = wrap_to_pi(np.roll(phi, -1, axis=-1) - phi)
    d2 = wrap_to_pi(2 * d1)
    return np.rint(np.sum(d2, axis=-1) / (2 * np.pi)).astype(np.int64)


def discrete_gaussian_probs(centers: np.ndarray, sigma: float) -> np.ndarray:
    w = np.exp(-0.5 * (centers.astype(float) / sigma) ** 2)
    return w / w.sum()


def main() -> None:
    rng = np.random.default_rng(11)
    N_hist = 100
    trials = 20_000

    phi = rng.uniform(0.0, 2 * np.pi, size=(trials, N_hist))
    q_samples = winding_2phi_batch(phi)
    mean_q = float(np.mean(q_samples))
    sigma_emp = float(np.std(q_samples))

    q_min, q_max = int(q_samples.min()), int(q_samples.max())
    centers = np.arange(q_min, q_max + 1)
    counts, _ = np.histogram(q_samples, bins=np.arange(q_min - 0.5, q_max + 1.5, 1.0))
    P_emp = counts / trials
    P_gauss = discrete_gaussian_probs(centers, sigma_emp)

    q_cont = np.linspace(q_min - 1, q_max + 1, 400)
    p_cont = np.exp(-0.5 * (q_cont / sigma_emp) ** 2) / (sigma_emp * np.sqrt(2 * np.pi))

    fig, ax = plt.subplots(figsize=(7.2, 4.2))

    w = 0.38
    ax.bar(centers - w / 2, P_emp, width=w, color="C0", alpha=0.75, label="MC $P_N(q)$")
    ax.plot(
        centers,
        P_gauss,
        "s--",
        color="C3",
        ms=4,
        lw=1.2,
        label=rf"discrete Gaussian ($\sigma={sigma_emp:.2f}$)",
    )
    ax.plot(q_cont, p_cont * 0.42, color="C2", lw=1.5, label=r"continuous $\mathcal{N}(0,\sigma^2)$ (scaled)")

    for mult, ls, alpha in [(1, "-", 0.9), (2, ":", 0.65)]:
        for sgn in (-1, 1):
            x = sgn * mult * sigma_emp
            if q_min - 1 <= x <= q_max + 1:
                ax.axvline(x, color="0.35", ls=ls, lw=1.0, alpha=alpha)

    ax.axvline(0, color="k", lw=0.8, alpha=0.5)
    ax.annotate(
        rf"$\langle q\rangle \approx {mean_q:.2f}$",
        xy=(0, max(P_emp) * 0.92),
        xytext=(0.55 * sigma_emp, max(P_emp) * 1.02),
        fontsize=10,
        ha="center",
        arrowprops=dict(arrowstyle="->", color="k", lw=0.9),
    )
    ax.annotate(
        rf"$-\sigma,\,+\sigma$",
        xy=(sigma_emp, 0),
        xytext=(sigma_emp + 0.8, max(P_emp) * 0.35),
        fontsize=9,
        color="0.35",
        arrowprops=dict(arrowstyle="->", color="0.35", lw=0.9),
    )
    ax.annotate(
        rf"$|q| \sim \sigma \approx {sigma_emp:.1f}$",
        xy=(-sigma_emp, max(P_emp) * 0.55),
        xytext=(-sigma_emp - 5.5, max(P_emp) * 0.78),
        fontsize=9,
        color="C0",
        arrowprops=dict(arrowstyle="->", color="C0", lw=0.9),
    )

    ax.set_xlabel(r"winding $W$")
    ax.set_ylabel(r"probability")
    ax.set_title(
        rf"Symmetric $P(W)$ at $N={N_hist}$: $\langle W\rangle\approx 0$, width $\sigma_W=\mathrm{{std}}(W)\approx {sigma_emp:.2f}$",
        fontsize=10.5,
    )
    ax.legend(loc="upper right", fontsize=8, framealpha=0.95)
    ax.grid(True, axis="y", alpha=0.3)

    fig.tight_layout()
    out = FIG_DIR / "winding_gaussian_sigma.png"
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    main()
