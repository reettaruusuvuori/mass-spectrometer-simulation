import ast
import numpy as np
import matplotlib.pyplot as plt

mass = 2.324754e-26 # kg
charge = 4.806530e-19 # C
B = 0.415 # T
v_0 = 1.0e5 # m/s

# calculate radius
R = mass*v_0 / (abs(charge)*B)

# Read data from fortran
data = np.loadtxt("output.txt")

# Extract columns
time = data[:, 0]
x = data[:, 1]
y = data[:, 2]

# Create figure
plt.figure(figsize=(8, 8))

# Plot trajectory
plt.plot(x, y, label="Trajectory", color = "blue", linewidth=2)

# Starting and ending points
plt.scatter(x[0], y[0], color="green", label="Start", zorder=3)
plt.scatter(x[-1], y[-1], color="red", label="End", zorder=3)

# Reference circles for magnet
theta = np.linspace(0, 2*np.pi, 500)

#R = 1.5
theta = np.linspace(0, 2*np.pi, 500)
d = 0.1

print("radius", R)

plt.plot(R*np.cos(theta), R*np.sin(theta), label="Magnet center radius")
plt.plot((R+d/2)*np.cos(theta), (R+d/2)*np.sin(theta), label="Outer wall", color = "green")
plt.plot((R-d/2)*np.cos(theta), (R-d/2)*np.sin(theta), label="Inner wall", color = "yellow")

plt.axis("equal")
plt.grid(True)
plt.legend()

plt.tight_layout()
plt.show()