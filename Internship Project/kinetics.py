import numpy as np
import matplotlib.pyplot as plt

betas = [4.0, 0.0, 1.0, 2.0, 3.0]
colors = ["blue", "green", "orange", "purple", "red"]

plt.figure(figsize=(10, 6))

for beta, color in zip(betas, colors):

    data = np.loadtxt(
        f"kinetics_beta_{beta:.6f}.txt",
        skiprows=1
    )

    plt.plot(
        data[:, 0] * 1e6,
        data[:, 1] * 1e6,
        color=color,
        label=fr"$B/B_L = {beta}$"
    )

plt.xlabel(r"Time $t$ ($\mu$s)", fontsize=14)
plt.ylabel(r"Current $I$ ($\mu$A)", fontsize=14)

plt.title(
    r"Recombination influence on current kinetics ($\alpha d = 1$)",
    fontsize=16
)

plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
plt.show()