import numpy as np
import matplotlib.pyplot as plt

files = [
    ("magnet_low.txt", "B too low", "#0000ff"),
    ("magnet_correct.txt", "Correct B", "#00FF00"),
    ("magnet_high.txt", "B too high", "#FF0000")
]

fig, ax = plt.subplots(figsize=(8, 8))

for filename, label, color in files:
    data = np.loadtxt(filename, comments="#")
    x = data[:, 1]
    y = data[:, 2]

    ax.plot(x, y, label=label, color=color, linewidth=1.5)

# Draw the magnet walls
theta = np.linspace(0, np.pi / 2, 200)

for r in [1.45, 1.55]:
    ax.plot(r*np.cos(theta), r*np.sin(theta), "k--")

# Magnet walls along x=0
ax.plot([0, 0], [1.45, 1.55], "k--")

ax.set_xlabel("x (m)")
ax.set_ylabel("y (m)")
ax.set_title("Magnetic field test")
ax.set_aspect("equal")
ax.grid(True)
ax.legend()
plt.show()