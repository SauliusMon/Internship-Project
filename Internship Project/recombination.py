
import numpy as np
import matplotlib.pyplot as plt

# Read data from C++ simulation
data = np.loadtxt("recombination.txt", ndmin=2)

# Sort data by beta
data = data[data[:, 0].argsort()]

# Extract columns
beta = data[:, 0]
Q = data[:, 1]
Q_normalized = data[:, 2]

# Plot
plt.figure(figsize=(8, 6))

plt.plot(beta, Q_normalized,
         color="blue",
         marker="o",
         markersize=6,
         linewidth=1.5)

plt.xlabel(r"$B/B_L$", fontsize=14)
plt.ylabel(r"$Q/Q_{gen}$", fontsize=14)

plt.title(r"Recombination influence ($\alpha d = 1$)")

plt.grid(True, alpha=0.3)
plt.tight_layout()

# Save and display
plt.savefig("recombination.png", dpi=300)
plt.show()