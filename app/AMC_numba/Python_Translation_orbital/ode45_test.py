import numpy as np
from scipy.integrate import odeint

# define the system of differential equations
def dydx(y, x):
    return np.array([y[1], -y[0]])

# define initial conditions
y0 = np.array([0, 1])

# define integration range
x_range = np.linspace(0, 10, 101)

# compute solution using ODE45 implementation
y_ode45 = ode45(dydx, y0, x_range)

# compute solution using SciPy's odeint function
y_odeint = odeint(dydx, y0, x_range)

# check that the two solutions match to within a tolerance
tolerance = 1e-6
assert np.allclose(y_ode45, y_odeint, rtol=tolerance, atol=tolerance)

# test the implementation with a known solution
y_exact = np.sin(x_range)
dy_exact = np.cos(x_range)
y0 = np.array([0, 1])
y_ode45 = ode45(dydx, y0, x_range)
assert np.allclose(y_ode45[:,0], y_exact, rtol=tolerance, atol=tolerance)
assert np.allclose(y_ode45[:,1], dy_exact, rtol=tolerance, atol=tolerance)
