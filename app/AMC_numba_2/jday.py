# -*- coding: utf-8 -*-
"""
Created on Tue Jun  4 00:20:25 2024

@author: abhij
"""


import numpy as np

def jday(yr, mon, day, hr, min, sec):
    jd = 367.0 * yr \
         - np.floor((7 * (yr + np.floor((mon + 9) / 12.0))) * 0.25) \
         + np.floor(275 * mon / 9.0) \
         + day + 1721013.5  # use - 678987.0 to go to mjd directly
    
    jdfrac = (sec + min * 60.0 + hr * 3600.0) / 86400.0
    
    # check jdfrac
    if jdfrac > 1.0:
        jd = jd + np.floor(jdfrac)
        jdfrac = jdfrac - np.floor(jdfrac)
    
    return jd, jdfrac

# Example usage
# yr = 2023
# mon = 6
# day = 28
# hr = 20
# min = 34
# sec = 56

year = 2024
month = 6
day = 2
hours = 12
minutes = 22
seconds = 34.580064000001585

jd, jdfrac = jday(year, month, day, hours, minutes, seconds)
print("Julian Date:", jd)
print("Julian Date Fraction:", jdfrac)