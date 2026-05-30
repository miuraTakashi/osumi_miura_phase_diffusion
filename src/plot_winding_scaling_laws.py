"""
Figure for phase_diffusion_notes.md — numerical support for scaling summary:

  stable uniform twist (2φ winding): |q| < N/4  (theory line vs typical |q| from random init)
  typical |q| width ~ sqrt(N)
  k_typ = 2π|q_typ|/N ~ 1/sqrt(N)   using |q_typ| = RMS(q)
  λ_φ,est = 2N/RMS(q) ~ 2√N

Same random-φ model and winding_2phi definition as verify_winding_statistics.py.
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from paths import FIG_DIR

RNG_SEED = 0

N_VALUES = np.unique(
    np.clip(np.rint(np.geomspace(30, 2600, num=14)).astype(int), 20, None)
)


def n_trials_for_N(n: int) -> int:
    return int(max(2000, min(18_000, round(20_000 / np.sqrt(n)))))


def wrap_to_pi(angle: np.ndarray) -> np.ndarray:
    return (angle + np.pi) % (2 * np.pi) - np.pi


def winding_2phi_batch(phi: np.ndarray) -> np.ndarray:
    d1 = wrap_to_pi(np.roll(phi, -1, axis=-1) - phi)
    d2 = wrap_to_pi(2 * d1)
    return np.rint(np.sum(d2, axis=-1) / (2 * np.pi)).astype(np.int64)


def main() -> None:
    rng = np.random.default_rng(RNG_SEED)
    Ns: list[float] = []
    rms_q: list[float] = []
    p99_abs: list[float] = []

    for n in N_VALUES:
        nt = n_trials_for_N(int(n))
        qs = []
        batch = 400 if n < 900 else 280
        for start in range(0, nt, batch):
            b = min(batch, nt - start)
            phi = rng.uniform(0.0, 2 * np.pi, size=(b, n))
            qs.append(winding_2phi_batch(phi))
        q = np.concatenate(qs).astype(float)
        rms = float(np.sqrt(np.mean(q**2)))
        p99 = float(np.percentile(np.abs(q), 99.0))
        Ns.append(float(n))
        rms_q.append(max(rms, 1e-6))
        p99_abs.append(p99)

    Ns = np.array(Ns)
    rms_q = np.array(rms_q)
    p99_abs = np.array(p99_abs)
    sqrtN = np.sqrt(Ns)
    inv_sqrtN = 1.0 / sqrtN

    # k_typ = 2π RMS(|q|)/N  (same order as k = 2π q_typ / N with signed RMS scale)
    k_typ = 2 * np.pi * rms_q / Ns
    lam_est = 2 * Ns / rms_q

    # linear fit: rms ~ c * sqrt(N)
    c_fit, _ = np.polyfit(sqrtN, rms_q, 1)
    rms_pred = c_fit * sqrtN

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.8))

    # (0,0) stable band vs typical |q|
    ax = axes[0, 0]
    ax.plot(Ns, 0.25 * Ns, "-", color="C3", lw=2.0, label=r"theory max stable $|q| \approx N/4$")
    ax.plot(Ns, p99_abs, "o-", color="C0", ms=5, lw=1.0, label=r"MC 99th pct. $|\,q\,|$ (random $\phi$ init.)")
    ax.fill_between(Ns, 0, 0.25 * Ns, color="C3", alpha=0.12)
    ax.set_xlabel(r"$N$")
    ax.set_ylabel(r"$|\,q\,|$")
    ax.set_title(r"(a) Typical initial $|q|$ stays $\ll N/4$ for large $N$")
    ax.legend(loc="upper left", fontsize=8)
    ax.grid(True, alpha=0.35)

    # (0,1) RMS(q) ~ sqrt(N)
    ax = axes[0, 1]
    ax.plot(sqrtN, rms_q, "o", color="C0", ms=6, label=r"MC $\sqrt{\langle q^2\rangle}$")
    ax.plot(sqrtN, rms_pred, "--", color="0.35", lw=1.5, label=rf"fit $\propto \sqrt{{N}}$ ($c={c_fit:.3f}$)")
    ax.set_xlabel(r"$\sqrt{N}$")
    ax.set_ylabel(r"$\sqrt{\langle q^2\rangle}$")
    ax.set_title(r"(b) Width of initial $q$: $\sqrt{\langle q^2\rangle}\sim \sqrt{N}$")
    ax.legend(loc="upper left", fontsize=8)
    ax.grid(True, alpha=0.35)

    # (1,0) k_typ vs 1/sqrt(N)
    ax = axes[1, 0]
    ax.plot(inv_sqrtN, k_typ, "s-", color="C1", ms=5, lw=1.0, label=r"$k_{\rm typ}=2\pi\langle q^2\rangle^{1/2}/N$")
    slope, ic = np.polyfit(inv_sqrtN, k_typ, 1)
    ax.plot(inv_sqrtN, slope * inv_sqrtN + ic, ":", color="0.35", lw=1.5, label=rf"linear fit (slope={slope:.3f})")
    ax.set_xlabel(r"$1/\sqrt{N}$")
    ax.set_ylabel(r"$k_{\rm typ}$")
    ax.set_title(r"(c) Wavenumber scale: $k_{\rm typ}\sim 1/\sqrt{N}$")
    ax.legend(loc="upper left", fontsize=8)
    ax.grid(True, alpha=0.35)

    # (1,1) lambda_est / sqrt(N) ~ const  =>  lambda ~ const * sqrt(N) (notes: const ~ 2 for C~1)
    ax = axes[1, 1]
    ratio = lam_est / sqrtN
    ax.plot(sqrtN, ratio, "^-", color="C2", ms=5, lw=1.0, label=r"$\lambda_{\phi,{\rm est}}/\sqrt{N}$")
    ax.axhline(2.0, color="0.45", ls=":", lw=1.5, label=r"notes sketch ($\sim 2$ if $C\sim 1$)")
    ax.axhline(np.mean(ratio[-4:]), color="0.35", ls="--", lw=1.2, label=rf"MC tail mean $\approx {np.mean(ratio[-4:]):.2f}$")
    ax.set_xlabel(r"$\sqrt{N}$")
    ax.set_ylabel(r"$\lambda_{\phi,{\rm est}}/\sqrt{N}$")
    ax.set_title(r"(d) $\lambda_{\phi,{\rm est}}=2N/\sqrt{\langle q^2\rangle}\propto\sqrt{N}$")
    ax.legend(loc="best", fontsize=7)
    ax.grid(True, alpha=0.35)

    fig.suptitle(
        r"Initial $2\phi$ winding statistics vs $N$ (uniform random $\phi$; numerical checks of scaling summary)",
        fontsize=12,
        y=1.01,
    )
    fig.tight_layout()
    out = FIG_DIR / "winding_scaling_laws.png"
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}  (c_fit={c_fit:.4f}, k slope={slope:.4f})")


if __name__ == "__main__":
    main()
