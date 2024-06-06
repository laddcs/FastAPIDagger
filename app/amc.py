import numpy as np
from scipy.integrate import odeint
from concurrent.futures import ProcessPoolExecutor
import uuid

results_store = {}

def f(y, t):
    k = 1
    xp = [0,0]
    xp[0] = y[1]
    xp[1] = -k * y[0]
    return xp

def solve_ode(y0):
    t = np.linspace(0, 100, 1000)
    y = odeint(f, y0, t)
    return y.tolist()

def parallel_solve(initial_conditions):
    with ProcessPoolExecutor() as executor:
        results = list(executor.map(solve_ode, initial_conditions))

    task_id = str(uuid.uuid4())
    results_store[task_id] = results
    return task_id