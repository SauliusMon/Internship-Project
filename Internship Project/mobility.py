import numpy as np
import matplotlib.pyplot as plt

voltages = [0.5, 1.0, 2.0, 5.0]
colors = ["green", "blue", "purple", "red"]

plt.figure(figsize=(10, 6))

for U, color in zip(voltages, colors):

    constant = np.loadtxt(
        f"mobility_constant_{U:.6f}.txt",
        skiprows=1
    )

    dynamic = np.loadtxt(
        f"mobility_dynamic_{U:.6f}.txt",
        skiprows=1
    )

    plt.plot(
        constant[:, 0] * 1e6,
        constant[:, 1] * 1e6,
        linestyle="--",
        color=color,
        label=f"U = {U} V, constant mobility"
    )

    plt.plot(
        dynamic[:, 0] * 1e6,
        dynamic[:, 1] * 1e6,
        linestyle="-",
        color=color,
        label=f"U = {U} V, time-dependent mobility"
    )

plt.xlabel(r"Time $t$ ($\mu$s)", fontsize=14)
plt.ylabel(r"Current $I$ ($\mu$A)", fontsize=14)

plt.title(
    "Influence of time-dependent mobility",
    fontsize=16
)

plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
plt.show()