import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

class VanDerPolOscillator:
    def __init__(self, mu=1.0, num_state_vars=2):
        self.mu = mu
        self.num_state_vars = num_state_vars

    def vdp_ode(self, t, y):
        """Defines the Van der Pol oscillator differential equation."""
        dydt = [y[1], self.mu * (1 - y[0]**2) * y[1] - y[0]]
        return dydt

    def forward_integrate(self, y0, t_span, t_eval=None):
        """Integrates the ODE forward in time."""
        sol = solve_ivp(self.vdp_ode, t_span, y0, t_eval=t_eval, method='RK45')
        return sol.t, sol.y

    def backward_integrate(self, y0, t_span, t_eval=None):
        """Integrates the ODE backward in time."""
        if t_eval is not None:
            t_eval = t_eval[::-1]  # Reverse t_eval for backward integration
        sol = solve_ivp(self.vdp_ode, (t_span[1], t_span[0]), y0, t_eval=t_eval, method='RK45')
        return sol.t[::-1], sol.y[:, ::-1]

    def set_parameters(self, mu=None, num_state_vars=None):
        """Sets the configuration parameters."""
        if mu is not None:
            self.mu = mu
        if num_state_vars is not None:
            self.num_state_vars = num_state_vars

    def get_parameters(self):
        """Gets the current configuration parameters."""
        return {'mu': self.mu, 'num_state_vars': self.num_state_vars}

    def plot_results(self, t, y):
        """Plots the results of the integration."""
        plt.figure(figsize=(10, 4))

        plt.subplot(1, 2, 1)
        plt.plot(t, y[0], label='x(t)')
        plt.plot(t, y[1], label='y(t)')
        plt.xlabel('Time')
        plt.ylabel('Values')
        plt.legend()
        plt.title('Time Series')

        plt.subplot(1, 2, 2)
        plt.plot(y[0], y[1])
        plt.xlabel('x(t)')
        plt.ylabel('y(t)')
        plt.title('Phase Space')

        plt.tight_layout()
        plt.show()

def vdp_general(x, c, k):
    """
    Van der Pol oscillator general function.
    
    Parameters:
        x : ndarray
            Input array of shape (2, n) where n is the number of points.
        c : float or ndarray
            Damping coefficient, can be a scalar or array of the same length as x.
        k : float or ndarray
            Stiffness coefficient, can be a scalar or array of the same length as x.
    
    Returns:
        f : ndarray
            Output array of the same shape as x containing the derivatives.
            
    # Example usage:
            x = np.array([[1, 2, 3], [4, 5, 6]])
            c = 1.0
            k = 1.0
            f = vdp_general(x, c, k)
            print(f)
    """
    
    if x.ndim == 1:
        x = x[:, np.newaxis]
    f = np.zeros_like(x)
    f[0] = x[1]
    f[1] = -2 * c * (x[0]**2 - 1) * x[1] - k * x[0]
    return f



