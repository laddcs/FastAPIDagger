# -*- coding: utf-8 -*-
"""
Created on Wed Jun  5 13:46:59 2024

@author: abhij
"""

import numpy as np
from numba import njit 

# @njit
def jday(year, month, day, hours, minutes, seconds):
    jd = 367.0 * year \
         - np.floor((7 * (year + np.floor((month + 9) / 12.0))) * 0.25) \
         + np.floor(275 * month / 9.0) \
         + day + 1721013.5  # use - 678987.0 to go to mjd directly
    
    jdfrac = (seconds + minutes * 60.0 + hours * 3600.0) / 86400.0
    
    # check jdfrac
    if jdfrac > 1.0:
        jd = jd + np.floor(jdfrac)
        jdfrac = jdfrac - np.floor(jdfrac)
    
    return jd, jdfrac