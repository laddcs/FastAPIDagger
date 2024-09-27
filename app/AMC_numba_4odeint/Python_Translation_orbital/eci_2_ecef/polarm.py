# -*- coding: utf-8 -*-
"""
Created on Tue Jun  4 00:47:35 2024

@author: abhij
"""

import numpy as np
from numba import njit 

# @njit
def polarm(xp, yp, ttt, opt):
    """
    Calculate the transformation matrix that accounts for polar motion.

    Args:
        xp (float): Polar motion coefficient (radians).
        yp (float): Polar motion coefficient (radians).
        ttt (float): Julian centuries of TT (00 theory only).
        opt (str): Method option ('01', '02', '80').

    Returns:
        np.ndarray: Transformation matrix for ECEF - PEF.
    """
    cosxp = np.cos(xp)
    sinxp = np.sin(xp)
    cosyp = np.cos(yp)
    sinyp = np.sin(yp)

    pm = np.zeros((3, 3))

    if opt == '80':
        pm[0, 0] = cosxp
        pm[0, 1] = 0.0
        pm[0, 2] = -sinxp
        pm[1, 0] = sinxp * sinyp
        pm[1, 1] = cosyp
        pm[1, 2] = cosxp * sinyp
        pm[2, 0] = sinxp * cosyp
        pm[2, 1] = -sinyp
        pm[2, 2] = cosxp * cosyp
    else:
        convrt = np.pi / (3600.0 * 180.0)
        sp = -47.0e-6 * ttt * convrt
        cossp = np.cos(sp)
        sinsp = np.sin(sp)

        pm[0, 0] = cosxp * cossp
        pm[0, 1] = -cosyp * sinsp + sinyp * sinxp * cossp
        pm[0, 2] = -sinyp * sinsp - cosyp * sinxp * cossp
        pm[1, 0] = cosxp * sinsp
        pm[1, 1] = cosyp * cossp + sinyp * sinxp * sinsp
        pm[1, 2] = sinyp * cossp - cosyp * sinxp * sinsp
        pm[2, 0] = sinxp
        pm[2, 1] = -sinyp * cosxp
        pm[2, 2] = cosyp * cosxp

    return pm

# # Example usage
# xp = 0.0001  # example value in radians
# yp = 0.0002  # example value in radians
# ttt = 0.1    # example value in Julian centuries
# opt = '01'   # example method option

# pm = polarm(xp, yp, ttt, opt)
# print("Transformation Matrix pm:\n", pm)