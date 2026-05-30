"""
1D phase diffusion experiments.

d phi_i / dt = a [ sin(2(phi_{i+1} - phi_i))
                 + sin(2(phi_{i-1} - phi_i)) ]

This script checks two things numerically:
1. The distribution of dominant final wavelengths from random initial phases.
2. The linear stability boundary for prescribed winding-number states.
"""

import numpy as np
import matplotlib.pyplot as plt

from paths import FIG_DIR


# ---- Parameters -----------------------------------------------------------
N_STABILITY = 100
N_VALUES = [50, 100, 200, 400]
a = 1.0
dt = 0.02
T_total = 80.0
steps = int(T_total / dt)

rng = np.random.default_rng(42)


def wrap_to_pi(angle):
    """Map angles to [-pi, pi)."""
    return (angle + np.pi) % (2 * np.pi) - np.pi


def rhs(phi):
    """Vectorized right-hand side for arrays with shape (..., N)."""
    return a * (
        np.sin(2 * (np.roll(phi, -1, axis=-1) - phi))
        + np.sin(2 * (np.roll(phi, 1, axis=-1) - phi))
    )


def integrate(phi0, n_steps=steps):
    """Euler integration. phi0 can be one state or a batch of states."""
    phi = np.array(phi0, dtype=float, copy=True)
    for _ in range(n_steps):
        phi += dt * rhs(phi)
    return phi


def winding_number(phi):
    """Winding number of the visible arrow phase phi around the ring."""
    dphi = wrap_to_pi(np.roll(phi, -1, axis=-1) - phi)
    return np.rint(np.sum(dphi, axis=-1) / (2 * np.pi)).astype(int)


def wavelength_from_winding(m, n_sites):
    """Number of sites per 2pi rotation. m=0 means no rotation."""
    m = np.asarray(m)
    wavelength = np.full(m.shape, np.inf, dtype=float)
    np.divide(n_sites, np.abs(m), out=wavelength, where=m != 0)
    return wavelength


def dominant_wavelength(phi, harmonic=1):
    """Estimate visible wavelength from the strongest Fourier mode."""
    n_sites = phi.shape[-1]
    z = np.exp(1j * harmonic * phi)
    spectrum = np.abs(np.fft.fft(z, axis=-1))
    spectrum[..., 0] = 0.0
    k_raw = np.argmax(spectrum, axis=-1)
    k_peak = np.minimum(k_raw, n_sites - k_raw)
    wavelength = np.full(k_peak.shape, np.inf, dtype=float)
    np.divide(harmonic * n_sites, k_peak, out=wavelength, where=k_peak != 0)
    return wavelength, k_peak


# ---- Experiment 1: random initial phases ---------------------------------
n_random_trials = 200
random_results = {}

print("\nRandom initial condition experiment")
print(f"N values = {N_VALUES}, trials = {n_random_trials}, T_total = {T_total}")
print("Dominant Fourier peak k of exp(2i phi), converted to arrow wavelength.")

for n_sites in N_VALUES:
    random_initial = rng.uniform(0, 2 * np.pi, size=(n_random_trials, n_sites))
    random_final = integrate(random_initial)
    random_lambda, random_k = dominant_wavelength(random_final, harmonic=2)
    unique_k, counts_k = np.unique(random_k, return_counts=True)
    random_results[n_sites] = {
        "lambda": random_lambda,
        "k_peak": random_k,
        "unique_k": unique_k,
        "counts_k": counts_k,
    }

    print(f"\nN = {n_sites}")
    for k_peak, count in zip(unique_k, counts_k):
        lam_text = "inf" if k_peak == 0 else f"{2 * n_sites / k_peak:.2f}"
        print(f"  k_peak = {k_peak:3d}: count = {count:3d}, lambda_phi = {lam_text}")


# ---- Experiment 2: prescribed winding-number states -----------------------
m_values = np.arange(0, 26)
perturbation_amplitude = 1.0e-4
perturbation_mode = 7
stability_time = 2.0
stability_steps = int(stability_time / dt)
i = np.arange(N_STABILITY)

growth_ratio = []

for m0 in m_values:
    base = 2 * np.pi * m0 * i / N_STABILITY
    eta0 = perturbation_amplitude * np.sin(
        2 * np.pi * perturbation_mode * i / N_STABILITY
    )
    final = integrate(base + eta0, n_steps=stability_steps)

    # The base twist is an exact stationary solution.  If the perturbation
    # norm shrinks, that twist is linearly stable for this perturbation mode.
    eta_final = wrap_to_pi(final - base)
    growth_ratio.append(np.linalg.norm(eta_final) / np.linalg.norm(eta0))

growth_ratio = np.array(growth_ratio)
theory_stable = np.cos(4 * np.pi * m_values / N_STABILITY) > 0
linear_prediction = np.exp(
    -8
    * a
    * np.cos(4 * np.pi * m_values / N_STABILITY)
    * np.sin(np.pi * perturbation_mode / N_STABILITY) ** 2
    * stability_time
)

print("\nPrescribed winding stability experiment")
print(f"N = {N_STABILITY}")
print("m0  lambda    cos(4pi m0/N)>0  measured_growth  linear_prediction")
for m0, is_stable, measured, predicted in zip(
    m_values, theory_stable, growth_ratio, linear_prediction
):
    lam_text = "inf" if m0 == 0 else f"{N_STABILITY / m0:6.2f}"
    print(f"{m0:2d}  {lam_text:>6}    {str(is_stable):>5}             "
          f"{measured:8.4f}          {predicted:8.4f}")


# ---- Plot ----------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))

for n_sites, result in random_results.items():
    axes[0].plot(
        result["unique_k"],
        result["counts_k"] / n_random_trials,
        "o-",
        label=f"N={n_sites}",
    )

axes[0].set_xlabel(r"dominant Fourier peak $k_{\rm peak}$ of $\exp(2i\phi)$")
axes[0].set_ylabel("probability")
axes[0].set_title("Final dominant Fourier-peak distribution from random initial phases")
axes[0].legend()

axes[1].semilogy(m_values, growth_ratio, "o-", label="simulation")
axes[1].semilogy(m_values, linear_prediction, "--", label="linear prediction")
axes[1].axhline(1.0, color="black", linewidth=0.8)
axes[1].axvline(N_STABILITY / 8, color="gray", linestyle=":", label=r"$\lambda=8$")
axes[1].set_xlabel("initial winding number m")
axes[1].set_ylabel("perturbation growth ratio")
axes[1].set_title(f"Linear stability of prescribed twists (N={N_STABILITY})")
axes[1].legend()

fig.tight_layout()
fig.savefig(FIG_DIR / "phase_diffusion_1d_experiments.png", dpi=150)
print("\nSaved figure -> fig/phase_diffusion_1d_experiments.png")


fig2, axes2 = plt.subplots(2, 2, figsize=(12, 8), sharey=True)
axes2 = axes2.ravel()
for ax, n_sites in zip(axes2, N_VALUES):
    result = random_results[n_sites]
    lambda_values = result["lambda"]
    finite_lambda = lambda_values[np.isfinite(lambda_values)]
    bins = np.arange(0, 2 * n_sites + 10, 10)
    ax.hist(finite_lambda, bins=bins, edgecolor="black")
    ax.set_title(f"N={n_sites}")
    ax.set_xlabel(r"$\lambda_\phi = 2N/k_{\rm peak}$")
    ax.set_ylabel("count")

fig2.suptitle("Final arrow-wavelength distributions for different N")
fig2.tight_layout()
fig2.savefig(FIG_DIR / "phase_diffusion_1d_N_sweep.png", dpi=150)
print("Saved figure -> fig/phase_diffusion_1d_N_sweep.png")
