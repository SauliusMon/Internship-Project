import numpy as np

data = np.loadtxt("current_vs_time2.000000.txt", skiprows=1)

t = data[:, 0]
I = data[:, 1]

Q = np.sum(0.5 * (I[1:] + I[:-1]) * np.diff(t))

Q_generated = 2.12602e-11

print("Initial current:", I[0])
print("Maximum current:", np.max(I))
print("Collected charge:", Q)
print("Q / Q_generated:", Q / Q_generated)
print("Final time:", t[-1])
print("Number of points:", len(t))