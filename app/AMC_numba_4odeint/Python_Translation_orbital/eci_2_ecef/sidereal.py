# -*- coding: utf-8 -*-
"""
Created on Tue Jun  4 00:13:17 2024

@author: abhij
"""

import numpy as np
from numba import njit 
# Constants
earthrot = 7.29211514670698e-5  # Earth's rotation rate in rad/s

# @njit
def gstime(jdut1):
    """
    Calculate the Greenwich Mean Sidereal Time (GMST) for a given Julian date.
    """
    tut1 = (jdut1 - 2451545.0) / 36525.0
    gmst = 280.46061837 + 360.98564736629 * (jdut1 - 2451545.0) + \
           0.000387933 * tut1**2 - (tut1**3) / 38710000.0
    gmst = np.deg2rad(gmst % 360.0)
    return gmst

# @njit
def sidereal(jdut1, deltapsi, meaneps, omega, lod, eqeterms):
    """
    Calculate the transformation matrix that accounts for the effects of sidereal time.

    Parameters:
        jdut1 (float): Julian centuries of UT1.
        deltapsi (float): Nutation angle in radians.
        meaneps (float): Mean obliquity of the ecliptic in radians.
        omega (float): Longitude of ascending node of the moon in radians.
        lod (float): Length of day in seconds.
        eqeterms (int): Terms for apparent sidereal time calculation (0 or 2).

    Returns:
        tuple: Transformation matrix (numpy.ndarray) and its time derivative.
    """
    # ------------------------ find gmst --------------------------
    gmst = gstime(jdut1)

    # ------------------------ find mean ast ----------------------
    # after 1997, kinematic terms apply as well as geometric in eqe
    if (jdut1 > 2450449.5) and (eqeterms > 0):
        ast = gmst + deltapsi * np.cos(meaneps) + \
              0.00264 * np.pi / (3600 * 180) * np.sin(omega) + \
              0.000063 * np.pi / (3600 * 180) * np.sin(2.0 * omega)
    else:
        ast = gmst + deltapsi * np.cos(meaneps)

    ast = ast % (2.0 * np.pi)
    thetasa = earthrot * (1.0 - lod / 86400.0)
    omegaearth = thetasa

    # Transformation matrix for pef - tod
    st = np.zeros((3, 3))
    st[0, 0] = np.cos(ast)
    st[0, 1] = -np.sin(ast)
    st[0, 2] = 0.0
    st[1, 0] = np.sin(ast)
    st[1, 1] = np.cos(ast)
    st[1, 2] = 0.0
    st[2, 0] = 0.0
    st[2, 1] = 0.0
    st[2, 2] = 1.0

    # Compute sidereal time rate matrix
    stdot = np.zeros((3, 3))
    stdot[0, 0] = -omegaearth * np.sin(ast)
    stdot[0, 1] = -omegaearth * np.cos(ast)
    stdot[0, 2] = 0.0
    stdot[1, 0] = omegaearth * np.cos(ast)
    stdot[1, 1] = -omegaearth * np.sin(ast)
    stdot[1, 2] = 0.0
    stdot[2, 0] = 0.0
    stdot[2, 1] = 0.0
    stdot[2, 2] = 0.0

    return st, stdot

# # Example usage:
# jdut1 = 2451545.0  # Example Julian date
# deltapsi = np.deg2rad(0.1)  # Example nutation angle in radians
# meaneps = np.deg2rad(23.4)  # Example mean obliquity of the ecliptic in radians
# omega = np.deg2rad(125.0)  # Example longitude of ascending node of the moon in radians
# lod = 0.002  # Example length of day in seconds
# eqeterms = 2  # Terms for apparent sidereal time calculation

# st, stdot = sidereal(jdut1, deltapsi, meaneps, omega, lod, eqeterms)
# print("Transformation Matrix (st):\n", st)
# print("Sidereal Time Rate Matrix (stdot):\n", stdot)