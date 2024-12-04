# -*- coding: utf-8 -*-
"""
Created on Mon Jun  3 23:59:24 2024

@author: abhij
"""

import numpy as np
from numba import njit 

# @njit
def precess(ttt, opt):
    """
    Calculate the transformation matrix for precession based on Julian centuries of TT
    and the specified option for the precession theory ('80' for the IAU 1976 theory, 
    '06' for the IAU 2000 theory).

    Parameters:
        ttt (float): Julian centuries of TT.
        opt (str): Method option ('80' for IAU 1976, '06' for IAU 2000).

    Returns:
        tuple: Transformation matrix (numpy.ndarray), and canonical precession angles 
               psia, wa, ea, xa (all in radians).
    """
    # Conversion factor from arcseconds to radians
    convrt = np.pi / (180.0 * 3600.0)
    ttt2 = ttt * ttt
    ttt3 = ttt2 * ttt

    # Initialize the precession matrix as an identity matrix
    prec = np.eye(3)

    if opt == '80':
        # IAU 1976 precession angles in arcseconds
        psia = 5038.7784 * ttt - 1.07259 * ttt2 - 0.001147 * ttt3
        wa   = 84381.448 + 0.05127 * ttt2 - 0.007726 * ttt3
        ea   = 84381.448 - 46.8150 * ttt - 0.00059 * ttt2 + 0.001813 * ttt3
        xa   = 10.5526 * ttt - 2.38064 * ttt2 - 0.001125 * ttt3

        zeta = 2306.2181 * ttt + 0.30188 * ttt2 + 0.017998 * ttt3
        theta = 2004.3109 * ttt - 0.42665 * ttt2 - 0.041833 * ttt3
        z = 2306.2181 * ttt + 1.09468 * ttt2 + 0.018203 * ttt3

    elif opt == '06':
        # IAU 2000 precession angles in arcseconds
        oblo = 84381.406
        psia = (((( -0.0000000951 * ttt + 0.000132851 ) * ttt - 0.00114045 ) * ttt - 1.0790069 ) * ttt + 5038.481507 ) * ttt
        wa   = ((((  0.0000003337 * ttt - 0.000000467 ) * ttt - 0.00772503 ) * ttt + 0.0512623 ) * ttt - 0.025754 ) * ttt + oblo
        ea   = (((( -0.0000000434 * ttt - 0.000000576 ) * ttt + 0.00200340 ) * ttt - 0.0001831 ) * ttt - 46.836769 ) * ttt + oblo
        xa   = (((( -0.0000000560 * ttt + 0.000170663 ) * ttt - 0.00121197 ) * ttt - 2.3814292 ) * ttt + 10.556403 ) * ttt

        zeta = (((( -0.0000003173 * ttt - 0.000005971 ) * ttt + 0.01801828 ) * ttt + 0.2988499 ) * ttt + 2306.083227 ) * ttt + 2.650545
        theta= (((( -0.0000001274 * ttt - 0.000007089 ) * ttt - 0.04182264 ) * ttt - 0.4294934 ) * ttt + 2004.191903 ) * ttt
        z    = ((((  0.0000002904 * ttt - 0.000028596 ) * ttt + 0.01826837 ) * ttt + 1.0927348 ) * ttt + 2306.077181 ) * ttt - 2.650545

    else:
        raise ValueError("Invalid option. Use '80' for IAU 1976 or '06' for IAU 2000.")

    # Convert units from arcseconds to radians
    psia = psia * convrt
    wa   = wa * convrt
    ea   = ea * convrt
    xa   = xa * convrt

    zeta = zeta * convrt
    theta = theta * convrt
    z = z * convrt

    # Calculate trigonometric functions
    coszeta = np.cos(zeta)
    sinzeta = np.sin(zeta)
    costheta = np.cos(theta)
    sintheta = np.sin(theta)
    cosz = np.cos(z)
    sinz = np.sin(z)

    # Form the transformation matrix MOD to J2000
    prec[0, 0] = coszeta * costheta * cosz - sinzeta * sinz
    prec[0, 1] = coszeta * costheta * sinz + sinzeta * cosz
    prec[0, 2] = coszeta * sintheta
    prec[1, 0] = -sinzeta * costheta * cosz - coszeta * sinz
    prec[1, 1] = -sinzeta * costheta * sinz + coszeta * cosz
    prec[1, 2] = -sinzeta * sintheta
    prec[2, 0] = -sintheta * cosz
    prec[2, 1] = -sintheta * sinz
    prec[2, 2] = costheta

    return prec, psia, wa, ea, xa

