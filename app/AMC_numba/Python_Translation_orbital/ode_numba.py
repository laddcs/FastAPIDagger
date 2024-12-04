import numpy as np
from scipy.integrate import odeint
from multiprocessing import Pool
import time
import matplotlib.pyplot as plt

# Define the differential equation for the harmonic oscillator
def harmonic_oscillator(y, t, omega):
    y1, y2 = y
    dydt = [y2, -omega**2 * y1]
    return dydt

# Wrapper function for the odeint call
def solve_ode(y0, t, omega):
    sol = odeint(harmonic_oscillator, y0, t, args=(omega,))
    return sol

# Function to be run in parallel
def parallel_solver(args):
    y0, t, omega = args
    return solve_ode(y0, t, omega)

if __name__ == "__main__":
    # Parameters
    omega = 1.0
    t = np.linspace(0, 10, 100)  # time points
    num_conditions = 1000        # number of initial conditions

    # Generate random initial conditions
    np.random.seed(0)
    y0_list = np.random.rand(num_conditions, 2)

    # Prepare arguments for parallel execution
    args_list = [(y0_list[i], t, omega) for i in range(num_conditions)]

    # Solve the ODEs in parallel
    start_time = time.time()
    with Pool() as pool:
        solutions = pool.map(parallel_solver, args_list)
    end_time = time.time()

    print(f"Elapsed time: {end_time - start_time:.2f} seconds")

    # Convert solutions to numpy array for easier handling
    solutions = np.array(solutions)

    # Plot the first few solutions
    plt.figure(figsize=(10, 6))
    for i in range(10):
        plt.plot(t, solutions[i, :, 0], label=f'Initial condition {i+1}')
    
    plt.xlabel('Time')
    plt.ylabel('Displacement')
    plt.legend()
    plt.title('Harmonic Oscillator Solutions for Multiple Initial Conditions')
    plt.show()