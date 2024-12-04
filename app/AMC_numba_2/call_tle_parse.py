# -*- coding: utf-8 -*-
"""
Created on Wed May 15 16:56:52 2024

@author: abhij
"""

from fun_tle_parse import *



Inclination, RAAN, Eccentricity, Argument_of_perigee, Mean_anomaly, Mean_motion, r_I, v_I = kep_elements()

# print(Eccentricity)
print("r_I ", r_I)
print("v_I ", v_I)


