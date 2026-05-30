"""
Compare 1D ring vs 2D square-lattice phase diffusion (nematic coupling).

Same ODE on each site:
  d phi / dt = a * sum_{nn} sin(2 (phi_nn - phi))

1D: two neighbors (periodic ring).
2D: four neighbors (periodic torus).

Produces fig/phase_diffusion_1d_vs_2d.png for the memo.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from paths import FIG_DIR

# Match spirit of phase_diffusion_1d.py
a = 1.0
dt = 0.02
T_total = 80.0
steps = int(T_total / dt)
rng = np.random.default_rng(7)

N_1D = 200
L_2D = 64  # L x L (96^2 * many Euler steps is slow; 64 is a practical default)

n_trials = 48


def wrap_to_pi(angle: np.ndarray) -> np.ndarray:
    return (angle + np.pi) % (2 * np.pi) - np.pi


def rhs_1d(phi: np.ndarray) -> np.ndarray:
    """phi shape (..., N)."""
    return a * (
        np.sin(2 * (np.roll(phi, -1, axis=-1) - phi))
        + np.sin(2 * (np.roll(phi, 1, axis=-1) - phi))
    )


def rhs_2d(phi: np.ndarray) -> np.ndarray:
    """phi shape (Ly, Lx). Periodic in both axes."""
    d = lambda rolled: np.sin(2 * (rolled - phi))
    return a * (
        d(np.roll(phi, -1, axis=0))
        + d(np.roll(phi, 1, axis=0))
        + d(np.roll(phi, -1, axis=1))
        + d(np.roll(phi, 1, axis=1))
    )


def integrate_1d(phi0: np.ndarray, n_steps: int) -> np.ndarray:
    phi = np.array(phi0, dtype=float, copy=True)
    for _ in range(n_steps):
        phi += dt * rhs_1d(phi)
    return phi


def integrate_2d(phi0: np.ndarray, n_steps: int) -> np.ndarray:
    phi = np.array(phi0, dtype=float, copy=True)
    for _ in range(n_steps):
        phi += dt * rhs_2d(phi)
    return phi


def dominant_mode_1d(phi: np.ndarray) -> tuple[float, int]:
    """
    Strongest FFT mode of exp(2 i phi) on the ring (same as phase_diffusion_1d).
    Returns (lambda_eff in sites, q_index) where lambda_eff = N / k_eff for 2phi harmonic.
    """
    n = phi.shape[-1]
    z = np.exp(2j * phi)
    spec = np.abs(np.fft.fft(z, axis=-1))
    spec[..., 0] = 0.0
    k_raw = np.argmax(spec, axis=-1)
    k_eff = np.minimum(k_raw, n - k_raw)
    if np.ndim(phi) == 1:
        ke = int(k_eff)
        if ke == 0:
            return float("inf"), 0
        return float(n) / ke, ke
    raise ValueError("expected 1d slice")


def dominant_mode_2d(phi: np.ndarray) -> tuple[float, float]:
    """
    Strongest k-mode of exp(2 i phi) on torus (exclude DC).

    Uses integer winding indices (kx, ky) from fftfreq * L and defines
    R = sqrt(kx^2 + ky^2).  Effective scale ~ L / R (sites), analogous to
    1D N / k_eff for the dominant Fourier shell.
    """
    ly, lx = phi.shape
    assert ly == lx
    L = ly
    z = np.exp(2j * phi)
    Z = np.fft.fft2(z)
    P = np.abs(Z) ** 2
    P[0, 0] = 0.0

    kx = np.fft.fftfreq(lx)[np.newaxis, :] * lx
    ky = np.fft.fftfreq(ly)[:, np.newaxis] * ly
    r = np.sqrt(kx**2 + ky**2)
    idx = int(np.argmax(P))
    r_peak = float(r.ravel()[idx])
    if r_peak < 1e-9:
        return float("inf"), 0.0
    return float(L) / r_peak, r_peak


def rms_nematic_gradient_1d(phi: np.ndarray) -> float:
    d = wrap_to_pi(np.roll(phi, -1) - phi)
    s = np.sin(2 * d)
    return float(np.sqrt(np.mean(s**2)))


def rms_nematic_gradient_2d(phi: np.ndarray) -> float:
    acc = []
    for ax in (0, 1):
        rolled = np.roll(phi, -1, axis=ax)
        d = wrap_to_pi(rolled - phi)
        acc.append(np.sin(2 * d))
    g = np.concatenate([x.ravel() for x in acc])
    return float(np.sqrt(np.mean(g**2)))


def main() -> None:
    lam1 = []
    lam2 = []
    g1 = []
    g2 = []

    for t in range(n_trials):
        phi0_1d = rng.uniform(0, 2 * np.pi, size=N_1D)
        phi0_2d = rng.uniform(0, 2 * np.pi, size=(L_2D, L_2D))

        p1 = integrate_1d(phi0_1d, steps)
        p2 = integrate_2d(phi0_2d, steps)

        l1, _ = dominant_mode_1d(p1)
        l2, _ = dominant_mode_2d(p2)
        lam1.append(l1)
        lam2.append(l2)
        g1.append(rms_nematic_gradient_1d(p1))
        g2.append(rms_nematic_gradient_2d(p2))

    lam1 = np.array(lam1)
    lam2 = np.array(lam2)
    g1 = np.array(g1)
    g2 = np.array(g2)

    # One representative snapshot (same RNG stream continuation)
    snap1 = integrate_1d(phi0_1d := rng.uniform(0, 2 * np.pi, size=N_1D), steps)
    snap2 = integrate_2d(
        rng.uniform(0, 2 * np.pi, size=(L_2D, L_2D)), steps
    )

    fig = plt.figure(figsize=(13.5, 8.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], hspace=0.35, wspace=0.28)

    ax0 = fig.add_subplot(gs[0, 0])
    x = np.arange(N_1D)
    ax0.scatter(x, wrap_to_pi(snap1), s=6, c=x, cmap="twilight", alpha=0.85)
    ax0.set_xlabel("site index")
    ax0.set_ylabel(r"$\phi_i$ (wrapped to $[-\pi,\pi)$)")
    ax0.set_title(
        rf"1D ring after $T={T_total}$, $N={N_1D}$, $a={a}$, Euler $\Delta t={dt}$"
    )

    ax1 = fig.add_subplot(gs[0, 1])
    im = ax1.imshow(
        np.cos(2 * snap2),
        origin="lower",
        cmap="RdBu_r",
        vmin=-1,
        vmax=1,
        interpolation="nearest",
    )
    ax1.set_xlabel("x index")
    ax1.set_ylabel("y index")
    ax1.set_title(
        rf"2D torus after same $T$: $\cos(2\phi)$ on ${L_2D}\times{L_2D}$ lattice"
    )
    fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04)

    axb = fig.add_subplot(gs[1, :])
    finite1 = lam1[np.isfinite(lam1)]
    finite2 = lam2[np.isfinite(lam2)]
    hi = max(finite1.max() if finite1.size else 0, finite2.max() if finite2.size else 0, 10.0)
    bins = np.linspace(0, hi, 36)
    axb.hist(
        finite1,
        bins=bins,
        alpha=0.55,
        label=rf"1D: $\lambda_{{\rm dom}}$ from $\exp(2i\phi)$ FFT ($n={n_trials}$)",
        color="tab:blue",
        density=True,
    )
    axb.hist(
        finite2,
        bins=bins,
        alpha=0.55,
        label=rf"2D: $\lambda_{{\rm dom}}\approx L/\|\mathbf{{k}}_{{\rm peak}}\|$ ($L={L_2D}$)",
        color="tab:orange",
        density=True,
    )
    axb.set_xlabel(r"dominant spatial scale $\lambda_{\rm dom}$ (sites)")
    axb.set_ylabel("density")
    axb.set_title(
        "Comparison of dominant scales after random uniform ICs "
        f"(same $a$, $\\Delta t$, $T$; nematic coupling $\\sin(2(\\phi_{{\\rm nn}}-\\phi_i)))$"
    )
    axb.legend(loc="upper right")

    fig.suptitle(
        "Phase diffusion: 1D ring vs 2D square lattice (nematic coupling)",
        fontsize=13,
        y=0.995,
    )
    out = FIG_DIR / "phase_diffusion_1d_vs_2d.png"
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print(f"Saved -> {out}")
    print(
        f"RMS sin(2 dphi) bonds: 1D mean={g1.mean():.4f} std={g1.std():.4f} | "
        f"2D mean={g2.mean():.4f} std={g2.std():.4f}"
    )


if __name__ == "__main__":
    main()
