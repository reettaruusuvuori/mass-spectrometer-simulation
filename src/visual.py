import numpy as np
import matplotlib.pyplot as plt

# Parameters

mass = 2.324754e-26       # kg
charge = 4.806530e-19     # C
B = 0.415                 # T

# Magnet geometry from assignment
R = 1.5                   # Centre radius (m)
d = 0.1                   # Magnet width (m)

inner_wall = R - d/2      # 1.45 m
outer_wall = R + d/2      # 1.55 m


# Read Fortran output

data = np.loadtxt("output.txt", ndmin=2)

time = data[:, 0]
x = data[:, 1]
y = data[:, 2]

# Calculate particle velocity from trajectory
if len(data) > 1:
    dt = np.diff(time)
    vx = np.diff(x) / dt
    vy = np.diff(y) / dt

    speed = np.sqrt(vx**2 + vy**2)
    mean_speed = np.mean(speed)

    # Theoretical cyclotron radius
    theoretical_radius = (
        mass * mean_speed / (abs(charge) * abs(B))
    )
else:
    theoretical_radius = 0.0



# Create figure

fig, ax = plt.subplots(figsize=(10, 10))

theta = np.linspace(0, np.pi/2, 500)


# Inner wall
ax.plot(
    inner_wall * np.cos(theta),
    inner_wall * np.sin(theta),
    color="orange",
    linewidth=2,
    label="Inner wall"
)

# Outer wall
ax.plot(
    outer_wall * np.cos(theta),
    outer_wall * np.sin(theta),
    color="green",
    linewidth=2,
    label="Outer wall"
)

# Magnet centre radius
ax.plot(
    R * np.cos(theta),
    R * np.sin(theta),
    color="black",
    linestyle="--",
    linewidth=1.5,
    label="Magnet centre radius"
)


# Particle trajectory

ax.plot(
    x, y,
    color="blue",
    linewidth=2,
    label="Particle trajectory"
)

# Starting point
ax.scatter(
    x[0], y[0],
    color="green",
    s=70,
    zorder=5,
    label="Start"
)

# Ending point
ax.scatter(
    x[-1], y[-1],
    color="red",
    s=70,
    zorder=5,
    label="End"
)


# Plot settings

ax.set_xlabel("x [m]")
ax.set_ylabel("y [m]")

ax.set_title("Accelerator Mass Spectrometer - Particle Trajectory")

ax.set_xlim(-0.1, 1.7)
ax.set_ylim(-0.1, 1.7)

ax.set_aspect("equal", adjustable="box")
ax.grid(True)
ax.legend(loc="best")

plt.tight_layout()
plt.show()
