import numpy as np
from scipy.integrate import odeint
import matplotlib.pyplot as plt

# Define the differential equation to solve
def dydx(y, x):
    return x + y

# Define the initial conditions
y0 = 1
x0 = 0

# Define the range of x values to solve over
xspan = np.linspace(0, 1, 101)

# Solve the differential equation using odeint
sol = odeint(dydx, y0, xspan)

# Extract the solution
y = sol[:, 0]

# Plot the solution
plt.plot(xspan, y)
plt.xlabel('x')
plt.ylabel('y')
plt.title('Solution to dy/dx = x + y')
plt.show()
