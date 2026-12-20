import numpy as np
import matplotlib.pyplot as plt

files = [
    ("filter_low.txt", "E too low"),
    ("filter_correct.txt", "Correct E"),
    ("filter_high.txt", "E too high")
]

fig, ax = plt.subplots(figsize=(8, 8))

for filename, label in files:
    data = np.loadtxt(filename, comments="#")
    ax.plot(data[:, 1], data[:, 2], label=label)

# Filter walls
theta = np.linspace(
    120*np.pi/180,
    150*np.pi/180,
    200
)

for r in [1.19, 1.21]:
    ax.plot(r*np.cos(theta), r*np.sin(theta), "k--")

ax.set_xlabel("x (m)")
ax.set_ylabel("y (m)")
ax.set_title("Particle trajectories in the electrostatic filter")
ax.set_aspect("equal")
ax.grid(True)
ax.legend()
plt.show()