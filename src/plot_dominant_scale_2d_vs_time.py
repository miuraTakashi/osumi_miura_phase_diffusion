"""
Track dominant spatial scale lambda_dom(t) during 2D Euler relaxation.

lambda_dom is read from the strongest non-DC mode of exp(2i phi) on an L x L torus:
  lambda_dom ~ L / ||k_peak||  (same convention as phase_diffusion_compare_1d2d.py).

Writes fig/dominant_scale_2d_vs_time.png
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from paths import FIG_DIR

a = 1.0
dt = 0.02
T_total = 80.0
L_2D = 64
N_PATHS = 40
RNG_SEED = 7
SAVE_EVERY = 10  # record every SAVE_EVERY Euler steps (and at t=0, T)


def rhs_2d(phi: np.ndarray) -> np.ndarray:
    d = lambda rolled: np.sin(2 * (rolled - phi))
    return a * (
        d(np.roll(phi, -1, axis=0))
        + d(np.roll(phi, 1, axis=0))
        + d(np.roll(phi, -1, axis=1))
        + d(np.roll(phi, 1, axis=1))
    )


def dominant_scale_2d(phi: np.ndarray) -> float:
    """Return lambda_dom ~ L/||k_peak||; inf if only uniform mode."""
    ly, lx = phi.shape
    assert ly == lx
    L = ly
    z = np.exp(2j * phi)
    P = np.abs(np.fft.fft2(z)) ** 2
    P[0, 0] = 0.0
    kx = np.fft.fftfreq(lx)[np.newaxis, :] * lx
    ky = np.fft.fftfreq(ly)[:, np.newaxis] * ly
    r = np.sqrt(kx**2 + ky**2)
    r_peak = float(r.ravel()[int(np.argmax(P))])
    if r_peak < 1e-9:
        return float("inf")
    return float(L) / r_peak


def fit_growth_prefactor(t: np.ndarray, y: np.ndarray, growth: np.ndarray) -> float:
    """Least-squares prefactor b in y ~ b * growth(t) (y, growth same shape)."""
    mask = (t > 0) & np.isfinite(y) & np.isfinite(growth) & (growth > 0)
    if not np.any(mask):
        return float("nan")
    g = growth[mask]
    coeff, _, _, _ = np.linalg.lstsq(g[:, None], y[mask], rcond=None)
    return float(coeff[0])


def theory_curves(
    t: np.ndarray, lam0: float, b_sqrt: float, b_log: float, a_coeff: float, l_box: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """sqrt(At), sqrt(At/log(At)), and saturated sqrt growth (fixed at lam0 for t=0)."""
    at = a_coeff * t
    pos = t > 0
    lam_sqrt = np.full_like(t, lam0, dtype=float)
    lam_log = np.full_like(t, lam0, dtype=float)
    lam_sqrt[pos] = lam0 + b_sqrt * np.sqrt(at[pos])
    at_pos = np.maximum(at[pos], np.exp(1.0))
    lam_log[pos] = lam0 + b_log * np.sqrt(at_pos / np.log(at_pos))
    lam_sat = np.minimum(l_box, lam_sqrt)
    return lam_sqrt, lam_log, lam_sat


def trace_lambda(phi0: np.ndarray, n_steps: int, save_every: int) -> tuple[np.ndarray, np.ndarray]:
    phi = np.array(phi0, dtype=np.float64, copy=True)
    times: list[float] = [0.0]
    scales: list[float] = [dominant_scale_2d(phi)]
    for step in range(1, n_steps + 1):
        phi += dt * rhs_2d(phi)
        if step % save_every == 0 or step == n_steps:
            times.append(step * dt)
            scales.append(dominant_scale_2d(phi))
    return np.array(times), np.array(scales)


def main() -> None:
    rng = np.random.default_rng(RNG_SEED)
    n_steps = int(np.ceil(T_total / dt))

    traces: list[np.ndarray] = []
    times: np.ndarray | None = None
    for _ in range(N_PATHS):
        phi0 = rng.uniform(0.0, 2 * np.pi, size=(L_2D, L_2D))
        t, lam = trace_lambda(phi0, n_steps, SAVE_EVERY)
        if times is None:
            times = t
        traces.append(lam)

    assert times is not None
    stack = np.vstack(traces)
    finite = np.isfinite(stack)
    median = np.full(stack.shape[1], np.nan)
    q25 = np.full(stack.shape[1], np.nan)
    q75 = np.full(stack.shape[1], np.nan)
    for j in range(stack.shape[1]):
        col = stack[finite[:, j], j]
        if col.size:
            median[j] = np.median(col)
            q25[j] = np.percentile(col, 25)
            q75[j] = np.percentile(col, 75)

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))

    ax = axes[0]
    for lam in traces:
        mask = np.isfinite(lam)
        ax.plot(times[mask], lam[mask], color="0.7", lw=0.8, alpha=0.45)
    lam0 = float(np.nanmedian(stack[:, 0]))
    growth_sqrt = np.sqrt(a * times)
    growth_log = np.sqrt(np.maximum(a * times, np.exp(1.0)) / np.log(np.maximum(a * times, np.exp(1.0))))
    b_sqrt = fit_growth_prefactor(times, median - lam0, growth_sqrt)
    b_log = fit_growth_prefactor(times, median - lam0, growth_log)
    lam_sqrt, lam_log, lam_sat = theory_curves(times, lam0, b_sqrt, b_log, a, float(L_2D))

    ax.fill_between(times, q25, q75, color="C0", alpha=0.25, label="25–75% over trials")
    ax.plot(times, median, color="C0", lw=2.0, label="median (sim.)")
    ax.plot(
        times,
        lam_sqrt,
        color="C3",
        ls="-",
        lw=2.0,
        label=rf"fit: $\lambda_0 + {b_sqrt:.2f}\sqrt{{at}}$",
    )
    ax.plot(
        times,
        lam_log,
        color="C2",
        ls="--",
        lw=1.8,
        label=rf"fit: $\lambda_0 + {b_log:.2f}\sqrt{{at/\log(at)}}$",
    )
    ax.plot(
        times,
        lam_sat,
        color="C4",
        ls=":",
        lw=1.8,
        label=rf"$\min(L,\,\lambda_0 + {b_sqrt:.2f}\sqrt{{at}})$, $L={L_2D}$",
    )
    ax.set_xlabel(r"time $t$")
    ax.set_ylabel(r"$\lambda_{\rm dom}$ (sites)")
    ax.set_title(
        rf"2D torus $L\times L={L_2D}^2$, $a={a}$, $\Delta t={dt}$, $T={T_total}$",
        fontsize=10,
    )
    ax.legend(loc="best", fontsize=8)
    ax.grid(True, alpha=0.35)

    ax = axes[1]
    dlam = stack[:, -1] - stack[:, 0]
    dlam_f = dlam[np.isfinite(dlam)]
    if dlam_f.size:
        lo, hi = int(np.floor(dlam_f.min())), int(np.ceil(dlam_f.max()))
        if lo == hi:
            bins = np.array([lo - 0.5, lo + 0.5])
        else:
            bins = np.arange(lo - 0.5, hi + 1.5, max(1.0, (hi - lo) / 20))
        ax.hist(dlam_f, bins=bins, color="C1", edgecolor="0.25")
    ax.axvline(0, color="C3", ls="--", lw=1.1, label=r"no net change")
    ax.set_xlabel(r"$\Delta\lambda_{\rm dom} = \lambda_{\rm dom}(T)-\lambda_{\rm dom}(0)$")
    ax.set_ylabel("count")
    ax.set_title(rf"{N_PATHS} random ICs", fontsize=10)
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, axis="y", alpha=0.35)

    fig.suptitle(
        r"2D dominant scale $\lambda_{\rm dom}(t)$ from $\exp(2i\phi)$ FFT peak",
        fontsize=12,
        y=1.02,
    )
    fig.tight_layout()
    out = FIG_DIR / "dominant_scale_2d_vs_time.png"
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")
    print(f"  median lambda_dom(0)={lam0:.2f},  at T={np.nanmedian(stack[:,-1]):.2f}")
    print(f"  fitted prefactors: b_sqrt={b_sqrt:.3f},  b_log={b_log:.3f}")


if __name__ == "__main__":
    main()
