"""
Plot 2phi winding W(t) during Euler relaxation (1D ring).

Same ODE and parameters as relax_compare_winding.py by default.
Writes fig/winding_q_vs_time.png for phase_diffusion_notes.md.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from paths import FIG_DIR

a = 1.0
dt = 0.02
T_total = 80.0
# Larger N gives a wider range of initial winding and richer q(t) trajectories.
N_SITES = 500
N_PATHS = 200
RNG_SEED = 123


def wrap_to_pi(angle: np.ndarray) -> np.ndarray:
    return (angle + np.pi) % (2 * np.pi) - np.pi


def rhs(phi: np.ndarray) -> np.ndarray:
    return a * (
        np.sin(2 * (np.roll(phi, -1, axis=-1) - phi))
        + np.sin(2 * (np.roll(phi, 1, axis=-1) - phi))
    )


def winding_2phi(phi: np.ndarray) -> int:
    d1 = wrap_to_pi(np.roll(phi, -1) - phi)
    d2 = wrap_to_pi(2 * d1)
    return int(np.rint(np.sum(d2) / (2 * np.pi)))


def trace_q(phi0: np.ndarray, n_steps: int) -> tuple[np.ndarray, np.ndarray]:
    """Return times (including 0) and q after each Euler step (length n_steps+1)."""
    phi = np.array(phi0, dtype=np.float64, copy=True)
    q_list = [winding_2phi(phi)]
    for _ in range(n_steps):
        phi += dt * rhs(phi)
        q_list.append(winding_2phi(phi))
    t = np.arange(n_steps + 1, dtype=np.float64) * dt
    return t, np.array(q_list, dtype=np.int64)


def main() -> None:
    rng = np.random.default_rng(RNG_SEED)
    n_steps = int(np.ceil(T_total / dt))
    t = np.arange(n_steps + 1, dtype=np.float64) * dt

    traces: list[np.ndarray] = []
    dq_list: list[int] = []
    for _ in range(N_PATHS):
        phi0 = rng.uniform(0.0, 2 * np.pi, size=N_SITES)
        q0 = winding_2phi(phi0)
        _, q_series = trace_q(phi0, n_steps)
        traces.append(q_series)
        dq_list.append(int(q_series[-1] - q0))

    dq_arr = np.array(dq_list, dtype=np.int64)
    slip_idx = np.where(dq_arr != 0)[0]
    no_slip_idx = np.where(dq_arr == 0)[0]

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))

    ax = axes[0]
    # Grey: no net change; highlight a few with slips
    for j in no_slip_idx:
        ax.step(
            t,
            traces[j],
            where="post",
            color="0.65",
            lw=0.9,
            alpha=0.35,
        )
    n_highlight_slip = min(6, len(slip_idx))
    for k, j in enumerate(slip_idx[:n_highlight_slip]):
        ax.step(
            t,
            traces[j],
            where="post",
            color=f"C{k % 10}",
            lw=1.6,
            alpha=0.95,
            label=rf"$W$ changes (trial {j})" if k < 3 else None,
        )
    if n_highlight_slip > 0:
        handles, labels = ax.get_legend_handles_labels()
        by_label = dict(zip(labels, handles))
        ax.legend(by_label.values(), by_label.keys(), loc="best", fontsize=8)
    ax.set_xlabel(r"time $t$")
    ax.set_ylabel(r"$2\phi$ winding $W(t)$")
    ax.set_title(
        rf"Euler: $W(t)$ on ring ($N={N_SITES}$, $a={a}$, $\Delta t={dt}$, $T={T_total}$)",
        fontsize=10,
    )
    ax.grid(True, axis="y", alpha=0.35)

    ax = axes[1]
    lo, hi = int(dq_arr.min()), int(dq_arr.max())
    if lo == hi:
        bins = np.array([lo - 0.5, lo + 0.5])
    else:
        bins = np.arange(lo - 0.5, hi + 1.5, 1.0)
    ax.hist(dq_arr, bins=bins, color="C0", edgecolor="0.25")
    ax.axvline(0, color="C3", ls="--", lw=1.1, label="no net change")
    ax.set_xlabel(r"$\Delta W = W(T) - W(0)$")
    ax.set_ylabel("count")
    ax.set_title(
        rf"{N_PATHS} trials: $P(\Delta W=0)={np.mean(dq_arr==0):.3f}$",
        fontsize=10,
    )
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, axis="y", alpha=0.35)

    fig.suptitle(r"$2\phi$ winding number vs time under relaxation", fontsize=12, y=1.02)
    fig.tight_layout()
    out = FIG_DIR / "winding_q_vs_time.png"
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")
    print(f"  slips (dq!=0): {np.sum(dq_arr != 0)} / {N_PATHS}")


if __name__ == "__main__":
    main()
