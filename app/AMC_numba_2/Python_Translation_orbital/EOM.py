# -*- coding: utf-8 -*-
"""
Created on Mon May  6 14:38:02 2024

@author: abhij
"""

import sys
# sys.path.insert(1, r'C:\Users\nheml\Repos\AMC')
from Python_Translation_orbital.Propagator import Propagator
from Python_Translation_orbital.WithinEpsilon import WithinEpsilon
from scipy.integrate import odeint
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
from numba import njit, cfunc


@njit
def Orbital_EquationofMotion(x,t):
    mu_E = 3.986004418e5;
    
    xp = [0,0,0,0,0,0]
    xp[0] = x[3]
    xp[1] = x[4]
    xp[2] = x[5]
    
    rad = np.sqrt(x[0]**2 + x[1]**2 + x[2]**2 )
    dat = coesa76(rad - 6378) 

    rho_v = dat.rho
    rho_val = float(rho_v)*1e9
    
    area = 0.0010428
    # mass = 148000
    mass = 200000
    # cD = 2.16
    cD = 2.5
    bc = mass/(area*cD)
    
    mag_vel = np.sqrt(x[3]**2 + x[4]**2 + x[5]**2 )

    vel = x[3]**2 + x[4]**2 + x[5]**2 

    d_x = 0.5*(1/bc)*rho_val*x[3]*mag_vel * 10
    d_y = 0.5*(1/bc)*rho_val*x[4]*mag_vel * 10
    d_z = 0.5*(1/bc)*rho_val*x[5]*mag_vel * 10
    j2 = J2_perturbation(1, np.array([x[0], x[1], x[2], x[3], x[4], x[5]]), mu_E,J2=Earth.J2.value, R=Earth.R.to(u.km).value)
    j3 = J3_perturbation(1, np.array([x[0], x[1], x[2], x[3], x[4], x[5]]), mu_E,J3=Earth.J3.value, R=Earth.R.to(u.km).value)

    
    xp[3] = ((-mu_E * x[0]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - d_x - (j2[0] + j3[0])
    xp[4] = ((-mu_E * x[1]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - d_y - (j2[1] + j3[1])
    xp[5] = ((-mu_E * x[2]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - d_z - (j2[2] + j3[2])
    
    return xp