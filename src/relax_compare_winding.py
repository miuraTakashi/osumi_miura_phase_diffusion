"""
Relaxation-only dynamics: compare 2phi winding W at t=0 and after integration.

Same ODE and Euler scheme as phase_diffusion_1d.py (a=1, dt, T_total).
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from paths import FIG_DIR

a = 1.0
dt = 0.02
T_total = 80.0
N_SITES = 80
N_TRIALS = 1200
RNG_SEED = 42


def wrap_to_pi(angle: np.ndarray) -> np.ndarray:
    return (angle + np.pi) % (2 * np.pi) - np.pi


def rhs(phi: np.ndarray) -> np.ndarray:
    return a * (
        np.sin(2 * (np.roll(phi, -1, axis=-1) - phi))
        + np.sin(2 * (np.roll(phi, 1, axis=-1) - phi))
    )


def euler_integrate(phi0: np.ndarray, n_steps: int, dt_local: float) -> np.ndarray:
    phi = np.array(phi0, dtype=np.float64, copy=True)
    for _ in range(n_steps):
        phi += dt_local * rhs(phi)
    return phi


def winding_2phi(phi: np.ndarray) -> np.ndarray:
    d1 = wrap_to_pi(np.roll(phi, -1, axis=-1) - phi)
    d2 = wrap_to_pi(2 * d1)
    return np.rint(np.sum(d2, axis=-1) / (2 * np.pi)).astype(np.int64)


def main() -> None:
    rng = np.random.default_rng(RNG_SEED)
    n_steps = int(np.ceil(T_total / dt))

    q0_list: list[np.ndarray] = []
    qf_list: list[np.ndarray] = []
    batch = 256
    for start in range(0, N_TRIALS, batch):
        b = min(batch, N_TRIALS - start)
        phi0 = rng.uniform(0.0, 2 * np.pi, size=(b, N_SITES))
        q0_list.append(winding_2phi(phi0))
        phi_f = euler_integrate(phi0, n_steps, dt)
        qf_list.append(winding_2phi(phi_f))

    q0 = np.concatenate(q0_list)
    qf = np.concatenate(qf_list)
    dq = qf - q0

    lo = int(min(q0.min(), qf.min()) - 1)
    hi = int(max(q0.max(), qf.max()) + 1)
    edges = np.arange(lo - 0.5, hi + 1.5, 1.0)
    H, xe, ye = np.histogram2d(q0, qf, bins=[edges, edges])

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.6))

    ax = axes[0]
    im = ax.imshow(
        H.T,
        origin="lower",
        aspect="auto",
        extent=[lo, hi, lo, hi],
        cmap="Blues",
    )
    ax.plot([lo, hi], [lo, hi], "r--", lw=1.0, alpha=0.85, label=r"$q_{\rm final}=q_{\rm init}$")
    ax.set_xlabel(r"initial $W$ ($2\phi$ winding)")
    ax.set_ylabel(r"final $W$ ($2\phi$ winding)")
    ax.set_title(
        rf"Euler relaxation only ($N={N_SITES}$, $T={T_total}$, $\Delta t={dt}$, trials={N_TRIALS})",
        fontsize=10,
    )
    ax.legend(loc="upper left", fontsize=8)
    fig.colorbar(im, ax=ax, label="count")

    ax = axes[1]
    d_edges = np.arange(dq.min() - 0.5, dq.max() + 1.5, 1.0)
    ax.hist(dq, bins=d_edges, color="C0", edgecolor="0.25", align="mid")
    ax.axvline(0, color="C3", ls="--", lw=1.2, label="no change")
    ax.set_xlabel(r"$\Delta W = W_{\rm final} - W_{\rm init}$")
    ax.set_ylabel("count")
    unchanged = float(np.mean(dq == 0))
    ax.set_title(
        rf"$P(\Delta W=0)={unchanged:.3f}$,  mean $\Delta W={np.mean(dq):.4f}$",
        fontsize=10,
    )
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, axis="y", alpha=0.35)

    fig.suptitle(
        r"Phase slip under relaxation: $2\phi$ winding $W$ before vs after",
        fontsize=12,
        y=1.02,
    )
    fig.tight_layout()
    out = FIG_DIR / "phase_slip_q_init_vs_final.png"
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")
    print(f"  P(unchanged)={unchanged:.4f},  mean dq={np.mean(dq):.5f},  std dq={np.std(dq):.4f}")


if __name__ == "__main__":
    main()
