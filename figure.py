"""Plot the exact contact loci in centered ratio coordinates."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

fig, axs = plt.subplots(1, 2, figsize=(9, 5.05))
navy = "#172f48"
orange = "#b5441c"
green = "#007264"
gray = "#526682"
fig.subplots_adjust(left=0.1, right=0.98, wspace=0.12, top=0.77, bottom=0.14)
fig.text(
    0.06,
    0.92,
    "How a resonant mode approaches the horizontal axis",
    size=16,
    weight="bold",
    color=navy,
)
fig.text(
    0.06,
    0.849,
    "The dark oval is the zero set of the meridional numerator. Colors show two fixed wavevector-ratio curves.",
    size=10.1,
    color=gray,
)
t = np.linspace(0, 2 * np.pi, 3000)
x = np.linspace(-1, 1, 7001)
# Use h as the parameter near the vertical tangencies.
u = np.sin(np.linspace(-np.pi / 2, np.pi / 2, 5001))
h = np.sqrt(np.maximum(0, 1 - u * u))
for i, ax in enumerate(axs):
    color = green if not i else orange
    for sign in [-1, 1]:
        ax.plot(u, sign * np.sqrt(h * (2 + h)), color=navy, lw=2.5)
    ax.set_aspect("equal")
    ax.set_xlim(-1.65, 2.95 if not i else 1.65)
    ax.set_ylim(-2.25, 2.25)
    ax.grid(color="#e3eaee", lw=0.65)
    ax.axhline(0, c="#adbcca", lw=0.9)
    ax.axvline(0, c="#adbcca", lw=0.9)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=5, colors=gray)
    ax.set_xlabel("X", color=navy)
    ax.set_title(
        ["Circle  /  cubic growth", "Ellipse  /  quartic growth"][i],
        color=color,
        weight="bold",
        size=12,
    )
axs[0].set_ylabel("Y", color=navy, rotation=0, labelpad=10, va="center")
axs[0].plot(
    0.75 + np.cos(t) * np.sqrt(65) / 4, np.sin(t) * np.sqrt(65) / 4, color=green, lw=1.8
)
axs[0].scatter(
    [-0.6, -0.6],
    np.array([-1, 1]) * np.sqrt(56) / 5,
    color=green,
    edgecolor="white",
    s=55,
    zorder=8,
)
axs[1].plot(np.cos(t) * np.sqrt(1.5), np.sin(t) * np.sqrt(3), color=orange, lw=1.8)
axs[1].scatter(
    [0, 0], [np.sqrt(3), -np.sqrt(3)], color=orange, edgecolor="white", s=55, zorder=8
)
fig.savefig("contact.png", dpi=160)
