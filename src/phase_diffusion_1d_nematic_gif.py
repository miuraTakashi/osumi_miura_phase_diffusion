"""
1D nematic phase diffusion animation.

This creates phase_diffusion_1d.gif using headless line segments instead of
arrows, so phi and phi + pi are displayed as the same nematic orientation.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.collections import LineCollection

from paths import FIG_DIR


# ---- Parameters -----------------------------------------------------------
N = 50
a = 1.0
dt = 0.02
T_total = 20.0
steps = int(T_total / dt)
save_every = 5
OUTPUT_GIF = FIG_DIR / "phase_diffusion_1d_N50.gif"

rng = np.random.default_rng(42)
phi = rng.uniform(0, 2 * np.pi, N)


def rhs(phi_now):
    return a * (
        np.sin(2 * (np.roll(phi_now, -1) - phi_now))
        + np.sin(2 * (np.roll(phi_now, 1) - phi_now))
    )


def line_segments(phi_now, length=0.9):
    x = np.arange(N)
    half = 0.5 * length
    dx = half * np.cos(phi_now)
    dy = half * np.sin(phi_now)
    return np.stack(
        [
            np.column_stack([x - dx, -dy]),
            np.column_stack([x + dx, dy]),
        ],
        axis=1,
    )


# ---- Time integration -----------------------------------------------------
frames_phi = [phi.copy()]
for step in range(steps):
    phi = phi + dt * rhs(phi)
    if (step + 1) % save_every == 0:
        frames_phi.append(phi.copy())

frames_phi = np.array(frames_phi)
n_frames = len(frames_phi)
print(f"Total frames: {n_frames}")


# ---- Visualization --------------------------------------------------------
fig, ax = plt.subplots(figsize=(12, 3))
ax.set_xlim(-0.5, N - 0.5)
ax.set_ylim(-1.2, 1.2)
ax.set_aspect("equal")
ax.set_xlabel("Oscillator index $i$")
ax.set_title(rf"1D nematic phase diffusion ($N={N}$, $a={a}$, Euler $\Delta t={dt}$)")
ax.axhline(0, color="grey", linewidth=0.3)

segments = line_segments(frames_phi[0])
colors = frames_phi[0] % np.pi
lines = LineCollection(segments, cmap="hsv", linewidths=3)
lines.set_array(colors)
lines.set_clim(0, np.pi)
ax.add_collection(lines)

time_text = ax.text(
    0.98,
    0.95,
    "",
    transform=ax.transAxes,
    ha="right",
    va="top",
    fontsize=10,
)

cbar = fig.colorbar(lines, ax=ax, pad=0.02, fraction=0.02)
cbar.set_label("Nematic orientation $\\phi\\;\\mathrm{mod}\\;\\pi$")
cbar.set_ticks([0, np.pi / 4, np.pi / 2, 3 * np.pi / 4, np.pi])
cbar.set_ticklabels(["0", "π/4", "π/2", "3π/4", "π"])


def update(frame_idx):
    phi_now = frames_phi[frame_idx]
    lines.set_segments(line_segments(phi_now))
    lines.set_array(phi_now % np.pi)
    t_now = frame_idx * save_every * dt
    time_text.set_text(f"$t = {t_now:.2f}$")
    return lines, time_text


ani = FuncAnimation(fig, update, frames=n_frames, interval=50, blit=False)

print("Saving GIF ...")
ani.save(OUTPUT_GIF, writer=PillowWriter(fps=20))
print(f"Saved -> {OUTPUT_GIF}")
