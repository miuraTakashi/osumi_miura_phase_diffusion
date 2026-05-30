"""
Numerically verify winding-number statistics vs N (phase_diffusion notes).

Model: d phi_i/dt = a [ sin(2(d+)) + sin(2(d-)) ], a=1 (same as phase_diffusion_1d.py).

1) Initial random uniform phi in [0,2pi): measure integer windings
   - m: arrow phi winding (same definition as phase_diffusion_1d.winding_number)
   - q: 2phi winding from sum_i wrap(2 * wrap(phi_{i+1}-phi_i)) / (2pi)
   Theory in notes: P(q=0) ~ sqrt(C/(pi N)) for large N => slope -1/2 on log-log.

2) Optional dynamics check: Euler to T_dyn (same dt as 1d script) on a subset of N
   with fewer trials — illustrates that final P(q=0) need not match initial scaling.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from paths import DATA_DIR, FIG_DIR

a = 1.0
RNG_SEED = 0

# --- Initial statistics (fast) ------------------------------------------------
N_VALUES = np.unique(
    np.clip(np.rint(np.geomspace(20, 2800, num=16)).astype(int), 12, None)
)


def n_trials_for_N(n: int) -> int:
    return int(max(1500, min(20_000, round(22_000 / np.sqrt(n)))))


# --- Dynamics subset (heavier) ------------------------------------------------
T_DYN = 40.0
DT = 0.02
N_FOR_DYN = np.array([40, 120, 400, 1200, 2400])
N_TRIALS_DYN = 500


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


def winding_phi(phi: np.ndarray) -> np.ndarray:
    dphi = wrap_to_pi(np.roll(phi, -1, axis=-1) - phi)
    return np.rint(np.sum(dphi, axis=-1) / (2 * np.pi)).astype(np.int64)


def winding_2phi(phi: np.ndarray) -> np.ndarray:
    d1 = wrap_to_pi(np.roll(phi, -1, axis=-1) - phi)
    d2 = wrap_to_pi(2 * d1)
    return np.rint(np.sum(d2, axis=-1) / (2 * np.pi)).astype(np.int64)


def se_binomial(p: float, n: int) -> float:
    return float(np.sqrt(max(p * (1 - p) / n, 0.0)))


def main() -> None:
    rng = np.random.default_rng(RNG_SEED)
    print(
        "Initial winding stats (no time integration; full trials per N).",
        flush=True,
    )

    rows = []
    for n in N_VALUES:
        n_trials = n_trials_for_N(int(n))
        m0_chunks: list[np.ndarray] = []
        q0_chunks: list[np.ndarray] = []
        batch = 512 if n < 1200 else 320
        for start in range(0, n_trials, batch):
            b = min(batch, n_trials - start)
            phi = rng.uniform(0.0, 2 * np.pi, size=(b, n))
            m0_chunks.append(winding_phi(phi))
            q0_chunks.append(winding_2phi(phi))

        m0 = np.concatenate(m0_chunks)
        q0 = np.concatenate(q0_chunks)
        p_m0 = float(np.mean(m0 == 0))
        p_q0 = float(np.mean(q0 == 0))

        rows.append(
            {
                "N": int(n),
                "trials": n_trials,
                "P_m0": p_m0,
                "P_q0": p_q0,
                "se_m0": se_binomial(p_m0, n_trials),
                "se_q0": se_binomial(p_q0, n_trials),
            }
        )
        print(
            f"N={n:4d} trials={n_trials:5d}  "
            f"P(q=0)={p_q0:.4f}±{se_binomial(p_q0, n_trials):.4f}  "
            f"P(m=0)={p_m0:.4f}",
            flush=True,
        )

    Ns = np.array([r["N"] for r in rows], dtype=float)
    Pq0 = np.array([r["P_q0"] for r in rows])
    mask = (Pq0 > 0) & (Ns > 25)
    logN = np.log(Ns[mask])
    logP = np.log(Pq0[mask])
    b, a = np.polyfit(logN, logP, 1)
    K_fit = float(np.exp(2 * a))

    print("\n--- Fit initial P(q=0) ~ sqrt(K/N) ---", flush=True)
    print(f"  log-log slope (expect ~ -0.5): {b:.4f}", flush=True)
    print(f"  K from fit (P = sqrt(K/N), same as C/pi in notes): K = {K_fit:.4f}", flush=True)
    print(f"  implied C = pi*K ~ {K_fit * np.pi:.4f}", flush=True)

    # Dynamics subset
    n_steps_dyn = int(np.ceil(T_DYN / DT))
    dyn_rows = []
    print(
        f"\nDynamics subset: Euler T={T_DYN}, dt={DT}, steps={n_steps_dyn}, "
        f"trials={N_TRIALS_DYN} per N",
        flush=True,
    )
    for n in N_FOR_DYN:
        mf_chunks: list[np.ndarray] = []
        qf_chunks: list[np.ndarray] = []
        batch = 180 if n > 1500 else 256
        for start in range(0, N_TRIALS_DYN, batch):
            b = min(batch, N_TRIALS_DYN - start)
            phi = rng.uniform(0.0, 2 * np.pi, size=(b, n))
            phi_f = euler_integrate(phi, n_steps_dyn, DT)
            mf_chunks.append(winding_phi(phi_f))
            qf_chunks.append(winding_2phi(phi_f))
        mf = np.concatenate(mf_chunks)
        qf = np.concatenate(qf_chunks)
        p_qf = float(np.mean(qf == 0))
        p_mf = float(np.mean(mf == 0))
        dyn_rows.append(
            {
                "N": int(n),
                "P_qf": p_qf,
                "P_mf": p_mf,
                "se_qf": se_binomial(p_qf, N_TRIALS_DYN),
            }
        )
        print(
            f"N={n:4d}  P(q=0) final={p_qf:.4f}±{se_binomial(p_qf, N_TRIALS_DYN):.4f}",
            flush=True,
        )

    N_dyn = np.array([d["N"] for d in dyn_rows], dtype=float)
    Pqf = np.array([d["P_qf"] for d in dyn_rows])

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    ax = axes[0]
    ax.loglog(Ns, Pq0, "o-", color="C0", label=r"initial $P(q=0)$")
    ax.loglog(N_dyn, Pqf, "s", color="C1", label=rf"final $P(q=0)$ (Euler, $T={T_DYN:g}$)")
    nn = np.geomspace(Ns.min(), Ns.max(), 200)
    ax.loglog(nn, np.sqrt(K_fit / nn), "k:", label=rf"$\sqrt{{K/N}}$, $K={K_fit:.2f}$")
    ax.set_xlabel(r"$N$")
    ax.set_ylabel(r"$P(q=0)$")
    ax.set_title(r"$2\phi$ winding: $q=0$ probability vs $N$")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, which="both", alpha=0.3)

    ax = axes[1]
    ax.plot(Ns, Pq0 * np.sqrt(Ns), "o-", color="C0", label=r"initial $P(q=0)\sqrt{N}$")
    ax.plot(N_dyn, Pqf * np.sqrt(N_dyn), "s--", color="C1", label=rf"final (subset)")
    ax.axhline(np.sqrt(K_fit), color="k", linestyle=":", label=rf"$\sqrt{{K}}={np.sqrt(K_fit):.3f}$")
    ax.set_xlabel(r"$N$")
    ax.set_ylabel(r"$P(q=0)\,\sqrt{N}$")
    ax.set_title(r"Plateau $\Rightarrow$ $P(q=0)\propto N^{-1/2}$ (initial)")
    ax.legend(loc="best", fontsize=8)
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    out_png = FIG_DIR / "winding_statistics_vs_N.png"
    fig.savefig(out_png, dpi=150)
    print(f"\nSaved figure -> {out_png}", flush=True)

    csv_path = DATA_DIR / "winding_statistics_vs_N.csv"
    with open(csv_path, "w", encoding="utf-8") as f:
        f.write("N,trials,P_m0_init,P_q0_init,se_m0_init,se_q0_init\n")
        for r in rows:
            f.write(
                f"{r['N']},{r['trials']},{r['P_m0']:.6f},{r['P_q0']:.6f},"
                f"{r['se_m0']:.6f},{r['se_q0']:.6f}\n"
            )
    with open(DATA_DIR / "winding_statistics_dynamics_subset.csv", "w", encoding="utf-8") as f:
        f.write("N,trials,T,dt,P_m0_final,P_q0_final,se_q0_final\n")
        for d in dyn_rows:
            f.write(
                f"{d['N']},{N_TRIALS_DYN},{T_DYN},{DT},{d['P_mf']:.6f},{d['P_qf']:.6f},"
                f"{d['se_qf']:.6f}\n"
            )
    print(f"Saved table -> {csv_path}", flush=True)
    print("Saved table -> data/winding_statistics_dynamics_subset.csv", flush=True)


if __name__ == "__main__":
    main()
