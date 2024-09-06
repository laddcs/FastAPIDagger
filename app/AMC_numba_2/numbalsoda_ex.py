# -*- coding: utf-8 -*-
"""
Created on Thu Jun 20 18:57:38 2024

@author: abhij
"""

# from numbalsoda import lsoda_sig, lsoda, dop853
# from numba import njit, cfunc
# import numpy as np

# @cfunc(lsoda_sig)
# def rhs(t, u, du, p):
#     du[0] = u[0]-u[0]*u[1]
#     du[1] = u[0]*u[1]-u[1]*p[0]
    
# @njit
# def test(u0, t_eval, data):
#     usol, success = lsoda(funcptr, u0, t_eval, data = data)
#     return usol


# funcptr = rhs.address # address to ODE function
# u0 = np.array([5.,0.8]) # Initial conditions
# data = np.array([1.0]) # data you want to pass to rhs (data == p in the rhs).
# t_eval = np.linspace(0.0,50.0,1000) # times to evaluate solution

# # integrate with lsoda method
# usol, success = lsoda(funcptr, u0, t_eval, data = data)

# # integrate with dop853 method
# usol1, success1 = dop853(funcptr, u0, t_eval, data = data)

# print('usol1: ',usol1)

# data1 = np.array([4.0])
# usol = test(u0, t_eval, data1) # this works!
# print('usol: ',usol)

from numbalsoda import lsoda_sig, lsoda, dop853
from numba import njit, cfunc
import numpy as np
import math 
from pyatmos import coesa76
from poliastro.core.perturbations import (
    atmospheric_drag_exponential,
    third_body,
    J2_perturbation,
    J3_perturbation
)
from poliastro.bodies import Earth, Moon
from astropy import units as u

@cfunc(lsoda_sig)
def rhs(t, x, xp, p):
    xp[0] = x[3]
    xp[1] = x[4]
    xp[2] = x[5]
    xp[3] = ((-p[0] * x[0]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - p[1] - (p[4] + p[7])
    xp[4] = ((-p[0] * x[1]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - p[2] - (p[5] + p[8])
    xp[5] = ((-p[0] * x[2]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - p[3] - (p[6] + p[9])
    
@njit
def test(u0, t_eval, data1):
    usol, success = lsoda(funcptr, u0, t_eval, data = data1, rtol=1e-11, atol=1e-12)
    return usol


np.set_printoptions(threshold=np.inf)
funcptr = rhs.address # address to ODE function
u0 = np.array([5.,0.8]) # Initial conditions
data = np.array([1.0]) # data you want to pass to rhs (data == p in the rhs).
t_eval = np.linspace(0.0,50.0,1000) # times to evaluate solution


Particles_To_Propagate =  np.array([ 4569.33090329, -3832.8029024,   2686.73228697, 4.54528561, 6.18728254, 1.3554477 ])
p0 = Particles_To_Propagate[0]
p1 = Particles_To_Propagate[1]
p2 = Particles_To_Propagate[2]
p3 = Particles_To_Propagate[3]
p4 = Particles_To_Propagate[4]
p5 = Particles_To_Propagate[5]
mu_E = 3.986004418e5
rad = np.sqrt(p0**2 + p1**2 + p2**2)
dat = coesa76(rad - 6378) 

                # print('Current_time_index------',Current_time_index)

rho_v = dat.rho
rho_val = float(rho_v)*1e9
    
area = 0.0010428
mass = 200000
cD = 2.5
bc = mass/(area*cD)
    
mag_vel = np.sqrt(p3**2 + p4**2 + p5**2 )
d_x = 0.5*(1/bc)*rho_val*p3*mag_vel
d_y = 0.5*(1/bc)*rho_val*p4*mag_vel
d_z = 0.5*(1/bc)*rho_val*p5*mag_vel
j2 = J2_perturbation(1, np.array([p0, p1, p2, p3, p4, p5]), mu_E,J2=Earth.J2.value, R=Earth.R.to(u.km).value)
j3 = J3_perturbation(1, np.array([p0, p1, p2, p3, p4, p5]), mu_E,J3=Earth.J3.value, R=Earth.R.to(u.km).value)

    
funcptr = rhs.address # address to ODE function
u0 = Particles_To_Propagate[:] # Initial conditions
data = np.array([mu_E,d_x,d_y,d_z,j2[0],j2[1],j2[2],j3[0],j3[1],j3[2]])

# t_eval = np.array([0, 60*60])
t_eval = np.linspace(0.0,3600.0*24*2,100000*5)
                # Integrator_Output, success = lsoda(funcptr, u0, [Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']], data = data, rtol=1.e-8,atol=1.e-8)
Integrator_Output = test(u0, t_eval, data) 




# # integrate with lsoda method
# usol, success = lsoda(funcptr, u0, t_eval, data = data)

# # integrate with dop853 method
# usol1, success1 = dop853(funcptr, u0, t_eval, data = data)

# print('usol1: ',usol1)

# data1 = np.array([4.0])
# usol = test(u0, t_eval, data1) # this works!
# print('usol: ',Integrator_Output)

# array_xt = np.array([First_Particle_X_Series, First_Particle_Y_Series, First_Particle_Z_Series])
# array_x = np.transpose(array_xt)
np.savetxt('pos_numba.txt', Integrator_Output, delimiter=',',fmt='%f')