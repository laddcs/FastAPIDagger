# -*- coding: utf-8 -*-
import numpy as np

# gravitational_perturbations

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
    # aJ_sum[0] =  aJ2[0] + aJ3[0] 
    # aJ_sum[1] =  aJ2[1] + aJ3[1] 
    # aJ_sum[2] =  aJ2[2] + aJ3[2] 

    return aJ_sum
