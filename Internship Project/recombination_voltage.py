import glob
import re
import numpy as np
import matplotlib.pyplot as plt

failai = sorted(glob.glob("recombination_*.txt"))

plt.figure(figsize=(8, 6))

for failas in failai:
    match = re.search(r"recombination_([0-9.]+)\.txt", failas)
    itampa = match.group(1) if match else "?"

    data = np.loadtxt(failas, ndmin=2)

    # Sort data by beta
    data = data[data[:, 0].argsort()]

    beta = data[:, 0]
    Q_normalized = data[:, 2]

    plt.plot(beta, Q_normalized,
             marker="o",
             markersize=6,
             linewidth=1.5,
             label=f"U = {itampa} V")

plt.xlabel(r"$B/B_L$", fontsize=14)
plt.ylabel(r"$Q/Q_{gen}$", fontsize=14)

plt.title(r"Recombination influence ($\alpha d = 1$)")

plt.legend(title="Voltage")
plt.grid(True, alpha=0.3)
plt.tight_layout()

plt.savefig("recombination.png", dpi=300)
plt.show()