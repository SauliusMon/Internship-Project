import numpy as np
import matplotlib.pyplot as plt

voltages = [5.0, 0.5, 1.0, 2.0]
colors = ["red", "green", "blue", "purple"]

plt.figure(figsize=(10, 6))

for U, color in zip(voltages, colors):

    off = np.loadtxt(f"diffusion_off_{U:.6f}.txt", skiprows=1)
    on = np.loadtxt(f"diffusion_on_{U:.6f}.txt", skiprows=1)

    # Remove non-positive values for logarithmic scales
    off = off[(off[:, 0] > 0) & (off[:, 1] > 0)]
    on = on[(on[:, 0] > 0) & (on[:, 1] > 0)]

    # Without diffusion
    plt.plot(
        off[:, 0] * 1e6,
        off[:, 1] * 1e6,
        linestyle="--",
        color=color,
        label=f"U = {U} V, without diffusion"
    )

    # With diffusion
    plt.plot(
        on[:, 0] * 1e6,
        on[:, 1] * 1e6,
        linestyle="-",
        color=color,
        label=f"U = {U} V, with diffusion"
    )

plt.xscale("log")
plt.yscale("log")

plt.xlabel(r"Time $t$ ($\mu$s)", fontsize=14)
plt.ylabel(r"Current $I$ ($\mu$A)", fontsize=14)

plt.title(r"Diffusion influence ($\alpha d = 10$)", fontsize=16)

plt.legend()
plt.grid(True, which="both", alpha=0.3)
plt.tight_layout()
plt.show()