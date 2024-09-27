# -*- coding: utf-8 -*-
"""
Created on Mon May  6 14:38:02 2024

@author: abhij
"""

import sys
# sys.path.insert(1, r'C:\Users\nheml\Repos\AMC')
# from Python_Translation_orbital.Propagator import Propagator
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
from Python_Translation_orbital.perturbations.Perturbations import perturbations

def bump(t,r, t_zero):  
    t1 =   t - t_zero
    r = r + t1/86400.0
    # print("t------: ", t)
    return r, t1

def Orbital_EquationofMotion(states,t,mu_E,jdt,t_diff, bol, t_zero, B_C):
    
    rx,ry,rz,vx,vy,vz = states

    #-------------------------------------Perturbing Accelerations-------------------------------------#
    par, t1 = bump(t,jdt, t_zero)
    # if (bol == 1):
    #     print("par: ", t1, par)
    perturbation_accelerations = np.zeros(3)
    perturbation_accelerations = perturbations(rx,ry,rz,vx,vy,vz, par, B_C)
    # jdt = jdt + t_diff
    # par, t1 = bump(t,jdt, t_zero)
    # if (bol == 1):
    #     # print("par: ", t1, par)
    #     print("par: ", t1, x[0])
    # print("t_diff: ", t_diff)
    # print("jdt + t_diff: ", jdt + t_diff)
    # print("\n")
    #--------------------------------------------------------------------------------------------------#

    radn = (rx**2 + ry**2 + rz**2)**1.5

    xp = [vx,vy,vz, ((-mu_E * rx) / (radn)) + 1*perturbation_accelerations[0], ((-mu_E * ry) / (radn)) + 1*perturbation_accelerations[1], ((-mu_E * rz) / (radn)) + 1*perturbation_accelerations[2]]
    
    return xp