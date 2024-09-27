import numpy as np
from scipy.integrate import odeint
from joblib import Parallel, delayed
import multiprocessing
from numbalsoda import lsoda_sig, lsoda, dop853
from numba import njit, cfunc
import math 

from poliastro.bodies import Earth, Moon
from astropy import units as u
# from Python_Translation_orbital.gravitational_perturbations import gravitational_perturbations
from Python_Translation_orbital.perturbations.Perturbations import perturbations

# 

@cfunc(lsoda_sig)
def rhs(t, x, xp, p):

    #-------------------------------------Perturbing Accelerations-------------------------------------#
    perturbation_accelerations = np.zeros(3)
    perturbation_accelerations = perturbations(x[0], x[1], x[2], x[3], x[4], x[5], p[1])
    #--------------------------------------------------------------------------------------------------#

    xp[0] = x[3]
    xp[1] = x[4]
    xp[2] = x[5]

    xp[3] = ((-p[0] * x[0]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + perturbation_accelerations[0]
    xp[4] = ((-p[0] * x[1]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + perturbation_accelerations[1]
    xp[5] = ((-p[0] * x[2]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + perturbation_accelerations[2]



    

@njit
def test(funcptr, u0, t_eval, data1):
    usol, success = lsoda(funcptr, u0, t_eval, data = data1, rtol=1e-11, atol=1e-12)
    return usol

def Propagate(Propagator_Inputs, Particles, rand_particle, jdt):
    Final_Particle_Data = []
    time_series = []

    Propagated_Inputs = Propagator_Inputs
    mu_E = 3.986004418e5
    num_Particles = len(Particles)
    num_dim = len(Particles[0])
    Propagated_Particles = np.zeros( (num_Particles, num_dim) )
        
    for index in range(num_Particles):
        funcptr = rhs.address # address to ODE function
        data = np.array([mu_E, jdt])
        t_eval = np.array([Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']])
        # t_eval = np.linspace(Propagator_Inputs['Initial_Time'],  Propagator_Inputs['Final_Time'], 10001)

        Integrator_Output = test(funcptr, Particles[index][:], t_eval, data)
        Propagated_Particles[index][:] = Integrator_Output [-1][:]
        

    if 'Track_First_Particle' in Propagator_Inputs.keys() and Propagator_Inputs['Track_First_Particle']:
        funcptr = rhs.address # address to ODE function
        u0 = Particles[index][:] # Initial conditions
        data_1 = np.array([mu_E, jdt])
        t_eval_1 = np.array([Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']])
        # t_eval_1 = np.linspace(Propagator_Inputs['Initial_Time'],  Propagator_Inputs['Final_Time'], 10001)
            
        Integrator_Output_1 = test(funcptr, u0, t_eval_1, data_1)
        Particle_series = Integrator_Output_1[:-1] #Want the entire time history
        Final_Particle_Data = [time_series[:-1], Particle_series]
        print("\n")

    return Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs
