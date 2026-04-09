import numpy as np
import matplotlib.pyplot as plt

# constants
G = 6.67e-11
M = 2.0e30

# Orbital parameters
a = 1.5e11
e = 0  # eccentricity (0 = circular, 0.1 = slight ellipse, etc.)

# time step
dt = 60 * 60 * 24 * 20  # 30 days in seconds

# starting position (x, y) at periapsis
r_peri = a * (1 - e)
x = r_peri
y = 0

# starting velocity (vx, vy) 
v = np.sqrt(G * M * (2 / r_peri - 1 / a))
vx = 0
vy = v

# Calculate exact period using Kepler's third law
period_seconds = 2 * np.pi * np.sqrt(a**3 / (G * M))
period_days = period_seconds / (60 * 60 * 24)
steps = int((period_seconds / dt) * 1.1) + 10

# lists to store positions
xs = []
ys = []

theta_prev = np.arctan2(y, x)
cumulative_theta = 0
period_time = None

for i in range(steps):
    r = np.sqrt(x**2 + y**2)

    ax = -G * M * x / r**3
    ay = -G * M * y / r**3

    vx = vx + ax * dt
    vy = vy + ay * dt

    x = x + vx * dt
    y = y + vy * dt

    xs.append(x)
    ys.append(y)

    theta = np.arctan2(y, x)
    delta_theta = theta - theta_prev
    if delta_theta < -np.pi:
        delta_theta += 2 * np.pi
    cumulative_theta += delta_theta
    if cumulative_theta >= 2 * np.pi and period_time is None:
        period_time = (i + 1) * dt
    theta_prev = theta

plt.plot(xs, ys)
plt.scatter(0, 0)  # the Sun

if period_time is not None:
    print(f"Numerical orbital period: {period_time} seconds, or {period_time / (60*60*24)} days")
    print(f"Analytical orbital period: {period_days} days")
else:
    print("Period not found within steps")
    print(f"Analytical orbital period: {period_days} days")

plt.gca().set_aspect('equal')
plt.show()
