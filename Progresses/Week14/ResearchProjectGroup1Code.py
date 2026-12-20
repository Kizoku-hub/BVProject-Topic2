# STEP 1: IMPORT LIBRARIES

import numpy as np                         # Numerical calculations.
import matplotlib.pyplot as plt            # Graph plotting.


# STEP 1: DEFINE CONSTANTS

g0 = 9.80665                               # Sea-level gravity (m/s^2).
R_E = 6_371_000.0                          # Earth's mean radius (m).
rho0 = 1.225                               # Sea-level air density (kg/m^3).
H = 8500.0                                 # Atmospheric scale height (m).

m0 = 50.0                                  # Initial rocket mass (kg).
mf = 30.0                                  # Rocket mass after propellant burnout (kg).
T0 = 1200.0                                # Engine thrust during burn 👎.
tb = 5.0                                   # Engine burn duration (s).

Cd = 0.50                                  # Drag coefficient.
A = 0.010                                  # Rocket reference area (m^2).
theta_deg = 85.0                           # Thrust angle from horizontal (degrees).
theta = np.deg2rad(theta_deg)              # Convert angle to radians.

dt = 0.01                                  # RK4 time step (s).
t_max = 500.0                              # Maximum simulation time (s).

mdot = (m0 - mf) / tb                      # Propellant mass flow rate (kg/s).


# STEP 2: DEFINE THE EQUATIONS OF MOTION

def rocket_equations(t, y):
    # Extract horizontal position, altitude, velocities, and mass.
    x, h, vx, vh, m = y

    # Prevent negative altitude in atmospheric calculations.
    h_air = max(h, 0.0)

    # Calculate air density at the current altitude.
    rho = rho0 * np.exp(-h_air / H)

    # Calculate total rocket speed.
    V = np.sqrt(vx**2 + vh**2)

    # Apply constant thrust during powered ascent.
    # Thrust becomes zero after the engine burns out.
    T = T0 if t < tb else 0.0

    # Resolve thrust into horizontal and vertical components.
    Tx = T * np.cos(theta)
    Th = T * np.sin(theta)

    # Calculate aerodynamic drag in each direction.
    Dx = -0.5 * rho * Cd * A * V * vx
    Dh = -0.5 * rho * Cd * A * V * vh

    # Calculate variable gravity at the current altitude.
    g = g0 * (R_E / (R_E + h_air))**2

    # Calculate horizontal acceleration.
    ax = (Tx + Dx) / m

    # Calculate vertical acceleration, including gravity.
    ah = (Th + Dh) / m - g

    # Calculate the mass change during the engine burn.
    dm_dt = -mdot if t < tb else 0.0

    # Return derivatives in state-vector order.
    return np.array([vx, vh, ax, ah, dm_dt])


# STEP 3: IMPLEMENT ONE RK4 TIME STEP

def rk4_step(t, y, step):
    # First derivative at the start of the time step.
    k1 = rocket_equations(t, y)

    # Second derivative at the first midpoint estimate.
    k2 = rocket_equations(t + step / 2, y + step * k1 / 2)

    # Third derivative at the improved midpoint estimate.
    k3 = rocket_equations(t + step / 2, y + step * k2 / 2)

    # Fourth derivative at the end of the time step.
    k4 = rocket_equations(t + step, y + step * k3)

    # Combine the four derivatives to calculate the next state.
    return y + (step / 6) * (k1 + 2*k2 + 2*k3 + k4)


# STEP 3: RUN THE SIMULATION

def simulate_rocket():
    # Set initial state: x, h, vx, vh, and mass.
    y = np.array([0.0, 0.0, 0.0, 0.0, m0])

    # Store the initial time and state.
    times = [0.0]
    states = [y.copy()]

    # Start at time zero.
    t = 0.0

    # Integrate until landing or the time limit.
    while t < t_max:
        # Advance the state by one RK4 time step.
        y_next = rk4_step(t, y, dt)

        # Calculate the time at the end of this step.
        t_next = t + dt

        # Detect when the rocket returns to ground level.
        if t_next > 0.0 and y_next[1] <= 0.0:
            # Estimate the fraction of the step before ground contact.
            fraction = y[1] / (y[1] - y_next[1])

            # Estimate the landing time.
            t_land = t + fraction * dt

            # Estimate the state at ground contact.
            y_land = y + fraction * (y_next - y)

            # Set altitude exactly to zero.
            y_land[1] = 0.0

            # Record the landing point.
            times.append(t_land)
            states.append(y_land.copy())
            break

        # Accept the new state.
        t = t_next
        y = y_next

        # Save the state for later analysis.
        times.append(t)
        states.append(y.copy())

    # Convert the results to NumPy arrays.
    times = np.array(times)
    states = np.array(states)

    # Extract the five state variables.
    x = states[:, 0]
    h = states[:, 1]
    vx = states[:, 2]
    vh = states[:, 3]
    mass = states[:, 4]

    # Find the index of maximum altitude.
    apogee_index = np.argmax(h)

    # Return all results and key flight measurements.
    return {
        "time": times,
        "x": x,
        "h": h,
        "vx": vx,
        "vh": vh,
        "mass": mass,
        "apogee_time": times[apogee_index],
        "max_altitude": h[apogee_index],
        "max_distance": np.max(x),
        "landing_time": times[-1],
        "landing_distance": x[-1],
    }


# STEP 4: RUN THE BASELINE SIMULATION

result = simulate_rocket()


# STEP 4: PRINT THE RESULTS

print("\nSOUNDING ROCKET SIMULATION RESULTS")
print("----------------------------------")
print(f"Time to apogee:    {result['apogee_time']:.2f} s")
print(f"Maximum altitude:  {result['max_altitude']:.2f} m")
print(f"Maximum distance:  {result['max_distance']:.2f} m")
print(f"Landing time:      {result['landing_time']:.2f} s")
print(f"Landing distance:  {result['landing_distance']:.2f} m")


# STEP 4: PLOT THE FOUR MAIN GRAPHS

fig, axes = plt.subplots(2, 2, figsize=(13, 9))

# Graph 1: Altitude versus time.
axes[0, 0].plot(result["time"], result["h"])
axes[0, 0].scatter(
    result["apogee_time"], result["max_altitude"], label="Apogee"
)
axes[0, 0].set_title("Altitude vs Time")
axes[0, 0].set_xlabel("Time (s)")
axes[0, 0].set_ylabel("Altitude (m)")
axes[0, 0].legend()
axes[0, 0].grid(True)

# Graph 2: Horizontal distance versus time.
axes[0, 1].plot(result["time"], result["x"])
axes[0, 1].set_title("Horizontal Distance vs Time")
axes[0, 1].set_xlabel("Time (s)")
axes[0, 1].set_ylabel("Distance (m)")
axes[0, 1].grid(True)

# Graph 3: Horizontal and vertical velocity versus time.
axes[1, 0].plot(result["time"], result["vx"], label="vx")
axes[1, 0].plot(result["time"], result["vh"], label="vh")
axes[1, 0].set_title("Velocity vs Time")
axes[1, 0].set_xlabel("Time (s)")
axes[1, 0].set_ylabel("Velocity (m/s)")
axes[1, 0].legend()
axes[1, 0].grid(True)

# Graph 4: Two-dimensional trajectory.
axes[1, 1].plot(result["x"], result["h"])
axes[1, 1].scatter(
    result["x"][np.argmax(result["h"])],
    result["max_altitude"],
    label="Apogee"
)
axes[1, 1].set_title("Rocket Trajectory")
axes[1, 1].set_xlabel("Horizontal Distance (m)")
axes[1, 1].set_ylabel("Altitude (m)")
axes[1, 1].legend()
axes[1, 1].grid(True)

# Adjust graph spacing.
plt.tight_layout()

# Display all four graphs.
plt.show()