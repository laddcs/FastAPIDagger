import numpy as np

def ode4(odefun, tspan, y0, *args):
    """
    Solve differential equations with a non-adaptive method of order 4.
    
    Parameters:
        odefun : callable
            Function that returns the derivative of y at t.
        tspan : array_like
            Sequence of time points for which to solve for y.
        y0 : array_like
            Initial condition on y (can be a vector).
        *args : tuple
            Additional arguments to pass to the derivative function.
    
    Returns:
        Y : ndarray
            Array containing the solution values at each time in tspan.
            Each row in Y corresponds to a time in tspan.
            
    Example usage:    
        import numpy as np
        import matplotlib.pyplot as plt
        import sys
        sys.path.append('src')
        from utils.integrators import ode4

        def vdp1(t, y):
            mu = 1.0
            dydt = [y[1], mu * (1 - y[0]**2) * y[1] - y[0]]
            return np.array(dydt)

        tspan = np.arange(0, 20, 0.1)
        y0 = [2, 0]
        y = ode4(vdp1, tspan, y0)

        plt.plot(tspan, y[:, 0])
        plt.xlabel('time')
        plt.ylabel('y[0]')
        plt.show()
    """
    
    tspan = np.asarray(tspan)
    y0 = np.asarray(y0)
    
    if tspan.ndim != 1:
        raise ValueError('TSPAN should be a vector of integration steps.')
    
    if y0.ndim != 1:
        raise ValueError('Y0 should be a vector of initial conditions.')
    
    h = np.diff(tspan)
    if np.any(np.sign(h[0]) * h <= 0):
        raise ValueError('Entries of TSPAN are not in order.')
    
    try:
        f0 = odefun(tspan[0], y0, *args)
    except Exception as e:
        raise ValueError(f'Unable to evaluate the ODEFUN at t0, y0. {e}')
    
    y0 = y0.reshape(-1, 1)
    if y0.shape != f0.shape:
        raise ValueError('Inconsistent sizes of Y0 and f(t0, y0).')
    
    neq = len(y0)
    N = len(tspan)
    Y = np.zeros((N, neq))
    F = np.zeros((4, neq))

    
    Y[0, :] = y0[:, 0] 
    
    for i in range(1, N):
        ti = tspan[i-1]
        hi = h[i-1]
        yi = Y[i-1, :]
        F[0, :] = odefun(ti, yi, *args)[:, 0]
        F[1, :] = odefun(ti + 0.5*hi, yi + 0.5*hi*F[0, :], *args)[:, 0]
        F[2, :] = odefun(ti + 0.5*hi, yi + 0.5*hi*F[1, :], *args)[:, 0]
        F[3, :] = odefun(tspan[i], yi + hi*F[2, :], *args)[:, 0]
        Y[i, :] = yi + (hi/6.0) * (F[0, :] + 2.0*F[1, :] + 2.0*F[2, :] + F[3, :])
    
    return Y
