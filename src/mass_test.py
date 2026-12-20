import numpy as np
import matplotlib.pyplot as plt

# Physical constants
e_charge = 1.602176634e-19
atomic_mass = 1.660539068e-27

# Fixed particle properties
charge_number = 3
kinetic_energy_MeV = 12.0

charge = charge_number * e_charge
kinetic_energy = kinetic_energy_MeV * 1e6 * e_charge

# Reference particle: C-14
reference_mass = 14 * atomic_mass
reference_velocity = np.sqrt(2 * kinetic_energy / reference_mass)

# Magnet geometry
magnet_radius = 1.5
inner_wall = 1.45
outer_wall = 1.55

# Calculate B for a C-14 orbit with radius 1.5 m
B = reference_mass * reference_velocity / (abs(charge) * magnet_radius)

print(f"Magnetic field: {B:.6f} T")

# Simulation parameters
dt = 1e-10
steps = 6000

# Mass numbers to test
mass_numbers = [10, 11, 12, 13, 14, 15, 16, 17, 18]

# Plot setup
fig, ax = plt.subplots(figsize=(9, 9))

# Draw magnet walls
theta = np.linspace(0, np.pi / 2, 300)

for r in [inner_wall, outer_wall]: ax.plot(r * np.cos(theta), r * np.sin(theta), "k--", linewidth=1)

# Results
results = []

# Simulate each mass
for A in mass_numbers:

    # Calculate particle mass
    mass = A * atomic_mass

    # Calculate initial speed.
    # Kinetic energy and charge state are fixed.
    velocity_initial = np.sqrt(2 * kinetic_energy / mass)

    # Initial position: top of the magnet
    x = 0.0
    y = magnet_radius

    # Initial velocity: positive x direction
    vx = velocity_initial
    vy = 0.0

    # Store trajectory
    x_values = [x]
    y_values = [y]

    outcome = "Maximum steps reached"

    # Time integration
    for i in range(steps):

        radius = np.sqrt(x**2 + y**2)

        # Check magnet walls
        if radius < inner_wall:
            outcome = "Inner wall"
            break

        if radius > outer_wall:
            outcome = "Outer wall"
            break

        # Check if particle has reached the magnet exit
        if i > 0 and y <= 0 and x > 0:
            outcome = "Reached exit"
            break

        # Magnetic Lorentz acceleration
        ax_acc = (charge / mass) * (vy * B)
        ay_acc = (charge / mass) * (-vx * B)

        # Euler integration (same update order as Fortran)
        vx = vx + ax_acc * dt
        vy = vy + ay_acc * dt

        x = x + vx * dt
        y = y + vy * dt

        # Save position
        x_values.append(x)
        y_values.append(y)

    # Plot trajectory
    ax.plot(x_values, y_values, label=f"C-{A}")

    # Calculate theoretical radius
    theoretical_radius = (mass * velocity_initial / (abs(charge) * B))

    results.append((A, velocity_initial, theoretical_radius, outcome))

# Plot formatting
ax.set_xlabel("x (m)")
ax.set_ylabel("y (m)")
ax.set_title("Magnetic analyzer: different particle masses")
ax.set_aspect("equal")
ax.grid(True)
ax.legend(title="Mass number")

plt.show()

# Print results
print("\nMass comparison")
print("A     Speed (m/s)     Radius (m)     Outcome")

for A, velocity, radius, outcome in results:
    print(f"{A:<5} {velocity:<15.4e} "
        f"{radius:<14.5f} {outcome}")
