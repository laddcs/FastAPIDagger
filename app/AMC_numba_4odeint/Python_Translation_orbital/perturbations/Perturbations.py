import numpy as np
# from Python_Translation_orbital.eci_2_ecef.precession import precess
# from Python_Translation_orbital.eci_2_ecef.nutation import nutation
# from Python_Translation_orbital.eci_2_ecef.sidereal import sidereal
# from Python_Translation_orbital.eci_2_ecef.polarm import polarm 
# from Python_Translation_orbital.eci_2_ecef.jDay import jday

import const
from Python_Translation_orbital.eci_2_ecef.eci_2_ecef import eci_2_ecef
from Python_Translation_orbital.eci_2_ecef.BFC_2_eci import BFC_2_eci
import math 
from pyatmos import coesa76
# from Python_Translation_orbital.eci_2_ecef.Atmospheric_density import coesa76

from numba import njit 

# @njit
def atmospheric_drag(r_ecef, v_ecef, B, rho):

    v_vec = v_ecef
    v = np.linalg.norm(v_vec)
    # B = C_D * A_over_m

    return -(1.0 / 2.0) * rho * B * v * v_vec

# @njit
def gravitational_perturbations(mu, r_bar, r):

    # aJ_sum = []
    aJ_sum = np.zeros(3)
    Re = 6378.14
    mu = 398600

    J2 = 0.001082  # J2 value
    J3 = -2.33936e-3 * J2  # J3 value
    J4 = -1.49601e-3 * J2  # J4 value
    J5 = -0.20995e-3 * J2  # J5 value
    J6 = 0.49941e-3 * J2  # J6 value


     # J2 perturbation acceleration
    aJ2 = np.zeros(3)
    aJ2_factor = -1.5 * J2 * (mu / r_bar**2) * (Re / r_bar)**2
    aJ2_common = (1 - 5 * r[2]**2 / r_bar**2)
    aJ2[0] = aJ2_factor * aJ2_common * r[0] / r_bar
    aJ2[1] = aJ2_factor * aJ2_common * r[1] / r_bar
    aJ2[2] = aJ2_factor * (3 - 5 * r[2]**2 / r_bar**2) * r[2] / r_bar

    # J3 perturbation acceleration
    aJ3 = np.zeros(3)
    aJ3_factor = 0.5 * J3 * (mu / r_bar**2) * (Re / r_bar)**3
    aJ3_common = 5 * (7 * r[2]**3 / r_bar**3 - 3 * r[2] / r_bar)
    aJ3[0] = aJ3_factor * aJ3_common * r[0] / r_bar
    aJ3[1] = aJ3_factor * aJ3_common * r[1] / r_bar
    aJ3[2] = aJ3_factor * 3 * (1 - 10 * r[2]**2 / r_bar**2 + (35 * r[2]**4) / (3 * r_bar**4))

    # J4 perturbation acceleration
    aJ4 = np.zeros(3)
    aJ4_factor = (5 / 8) * J4 * (mu / r_bar**2) * (Re / r_bar)**4
    aJ4_common = (3 - 42 * r[2]**2 / r_bar**2 + 63 * r[2]**4 / r_bar**4)
    aJ4[0] = aJ4_factor * aJ4_common * r[0] / r_bar
    aJ4[1] = aJ4_factor * aJ4_common * r[1] / r_bar
    aJ4[2] = aJ4_factor * (15 - 70 * r[2]**2 / r_bar**2 + 63 * r[2]**4 / r_bar**4) * r[2] / r_bar

    # J5 perturbation acceleration
    aJ5 = np.zeros(3)
    aJ5_factor = (1 / 8) * J5 * (mu / r_bar**2) * (Re / r_bar)**5
    aJ5_common = 3 * (35 * r[2] / r_bar - 210 * r[2]**3 / r_bar**3 + 231 * r[2]**5 / r_bar**5)
    aJ5[0] = aJ5_factor * aJ5_common * r[0] / r_bar
    aJ5[1] = aJ5_factor * aJ5_common * r[1] / r_bar
    aJ5[2] = aJ5_factor * (693 * r[2]**6 / r_bar**6 - 945 * r[2]**4 / r_bar**4 + 315 * r[2]**2 / r_bar**2 - 15)

    # J6 perturbation acceleration
    aJ6 = np.zeros(3)
    aJ6_factor = -(1 / 16) * J6 * (mu / r_bar**2) * (Re / r_bar)**6
    aJ6_common = (35 - 945 * r[2]**2 / r_bar**2 + 3465 * r[2]**4 / r_bar**4 - 3003 * r[2]**6 / r_bar**6)
    aJ6[0] = aJ6_factor * aJ6_common * r[0] / r_bar
    aJ6[1] = aJ6_factor * aJ6_common * r[1] / r_bar
    aJ6[2] = aJ6_factor * (245 - 2205 * r[2]**2 / r_bar**2 + 4851 * r[2]**4 / r_bar**4 - 3003 * r[2]**6 / r_bar**6) * r[2] / r_bar


    aJ_sum[0] =  aJ2[0] + aJ3[0] + aJ4[0] + aJ5[0] + aJ6[0]
    aJ_sum[1] =  aJ2[1] + aJ3[1] + aJ4[1] + aJ5[1] + aJ6[1]
    aJ_sum[2] =  aJ2[2] + aJ3[2] + aJ4[2] + aJ5[2] + aJ6[2]

    return aJ_sum

# @njit
def perturbations(rx, ry, rz, vx, vy, vz, jdt, B_C):
    r_eci = np.array([rx, ry, rz]) 
    v_eci = np.array([vx, vy, vz])

    mu_E = 3.986004418e5
    ttt = (jdt - 2451545.0)/36525.0

    # lod  =  0.0015563;  # Excess length of day in seconds
    # xp = 4.982575644867034e-07
    # yp = 1.213207451882125e-06

    lod = -0.0008267 # For DC TLE 
    xp = 5.959620656e-07 # For DC TLE 
    yp = 2.322330255e-06 # For DC TLE

    eqeterms = 2  # Terms for ast calculation

    conv = const.pi / (180.0*3600.0)
    ddpsi = -0.052195 * conv; #" to rad
    ddeps = -0.003875 * conv

    r_ecef, v_ecef = eci_2_ecef(r_eci, v_eci, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)
    
    #-----------Atmospheric Drag-----------#
    # rad = np.linalg.norm([r_eci[0], r_eci[1], r_eci[2]])
    rad = np.sqrt(r_eci[0]**2 + r_eci[1]**2 + r_eci[2]**2)
    dat = coesa76(rad - 6378) 
    rho_v = dat.rho
    rho_val = float(rho_v)*1e9
    # bc = 1/0.00009362
    # bc = 0.00009362 # DC
    # bc = 0.00000613
    # bc = 0.00000064
    # bc = 0.00000066 # Paris_2
    # print("/////////////////////////////-----------------------------: ", B_C)
    bc = float(B_C)
    
    acc_drag = atmospheric_drag(r_ecef, v_ecef, bc, rho_val)

    #-----------Jn-----------#
    aJ = gravitational_perturbations(mu_E, rad, r_ecef)

    #-----------Sum_perturbations-----------#
    acc = np.zeros(3)

    acc[0] = 0*acc_drag[0] + aJ[0]
    acc[1] = 0*acc_drag[1] + aJ[1]
    acc[2] = 0*acc_drag[2] + aJ[2]

    a_eci = BFC_2_eci(r_ecef, v_ecef, acc, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)

    return a_eci




    

