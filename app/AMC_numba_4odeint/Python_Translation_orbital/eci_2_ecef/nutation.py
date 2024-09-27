# -*- coding: utf-8 -*-
"""
Created on Tue Jun  4 00:18:48 2024

@author: abhij
"""
import sys
import os
sys.path.append(os.path.abspath("Python_Translation_orbital/eci_2_ecef"))
import numpy as np
from numba import njit 
# from iau80in import iau80in

# Constants
deg2rad = np.pi / 180.0

# @njit
def iau80in():
    # Conversion factor from 0.0001" to radians
    convrt = 0.0001 * np.pi / (180 * 3600.0)

    # Load the nutation data from nut80.dat file
    nut80 = np.loadtxt('nut80.dat')

    # Extracting integer and real parts
    iar80 = nut80[:, :5].astype(int)
    rar80 = nut80[:, 5:9]

    # Convert rar80 values using the conversion factor

    for i in range(0, 106, 1):
           for j in range(0, 4, 1):
               rar80[i,j]= rar80[i,j] * convrt

    # rar80 = rar80 * convrt
    
    # print('rar80 ', rar80)

    return iar80, rar80

# @njit
def fundarg(ttt, opt):
    # """
    # Calculate fundamental arguments based on the IAU 1980 model.
    # This is a placeholder function. The actual implementation will use
    # astronomical formulas to calculate these values.
    # """
    # l = 0.0  # Placeholder value
    # l1 = 0.0  # Placeholder value
    # f = 0.0  # Placeholder value
    # d = 0.0  # Placeholder value
    # omega = 0.0  # Placeholder value
    # return l, l1, f, d, omega, 0, 0, 0, 0, 0, 0, 0, 0, 0
    
    deg2rad = np.pi / 180.0

    ttt2 = ttt * ttt
    ttt3 = ttt2 * ttt
    ttt4 = ttt2 * ttt2

    if opt == '06':
        l = (134.96340251 + (1717915923.2178 * ttt + 31.8792 * ttt2 + 0.051635 * ttt3 - 0.00024470 * ttt4) / 3600.0) * deg2rad
        l1 = (357.52910918 + (129596581.0481 * ttt - 0.5532 * ttt2 + 0.000136 * ttt3 - 0.00001149 * ttt4) / 3600.0) * deg2rad
        f = (93.27209062 + (1739527262.8478 * ttt - 12.7512 * ttt2 - 0.001037 * ttt3 + 0.00000417 * ttt4) / 3600.0) * deg2rad
        d = (297.85019547 + (1602961601.2090 * ttt - 6.3706 * ttt2 + 0.006593 * ttt3 - 0.00003169 * ttt4) / 3600.0) * deg2rad
        omega = (125.04455501 + (-6962890.5431 * ttt + 7.4722 * ttt2 + 0.007702 * ttt3 - 0.00005939 * ttt4) / 3600.0) * deg2rad
        lonmer = (252.250905494 + 149472.6746358 * ttt) * deg2rad
        lonven = (181.979800853 + 58517.8156748 * ttt) * deg2rad
        lonear = (100.466448494 + 35999.3728521 * ttt) * deg2rad
        lonmar = (355.433274605 + 19140.299314 * ttt) * deg2rad
        lonjup = (34.351483900 + 3034.90567464 * ttt) * deg2rad
        lonsat = (50.0774713998 + 1222.11379404 * ttt) * deg2rad
        lonurn = (314.055005137 + 428.466998313 * ttt) * deg2rad
        lonnep = (304.348665499 + 218.486200208 * ttt) * deg2rad
        precrate = (1.39697137214 * ttt + 0.0003086 * ttt2) * deg2rad

    elif opt == '02':
        l = (134.96340251 + (1717915923.2178 * ttt) / 3600.0) * deg2rad
        l1 = (357.52910918 + (129596581.0481 * ttt) / 3600.0) * deg2rad
        f = (93.27209062 + (1739527262.8478 * ttt) / 3600.0) * deg2rad
        d = (297.85019547 + (1602961601.2090 * ttt) / 3600.0) * deg2rad
        omega = (125.04455501 + (-6962890.5431 * ttt) / 3600.0) * deg2rad
        lonmer = 0.0
        lonven = 0.0
        lonear = 0.0
        lonmar = 0.0
        lonjup = 0.0
        lonsat = 0.0
        lonurn = 0.0
        lonnep = 0.0
        precrate = 0.0

    elif opt == '96':
        l = (134.96340251 + (1717915923.2178 * ttt + 31.8792 * ttt2 + 0.051635 * ttt3 - 0.00024470 * ttt4) / 3600.0) * deg2rad
        l1 = (357.52910918 + (129596581.0481 * ttt - 0.5532 * ttt2 - 0.000136 * ttt3 - 0.00001149 * ttt4) / 3600.0) * deg2rad
        f = (93.27209062 + (1739527262.8478 * ttt - 12.7512 * ttt2 + 0.001037 * ttt3 + 0.00000417 * ttt4) / 3600.0) * deg2rad
        d = (297.85019547 + (1602961601.2090 * ttt - 6.3706 * ttt2 + 0.006593 * ttt3 - 0.00003169 * ttt4) / 3600.0) * deg2rad
        omega = (125.04455501 + (-6962890.2665 * ttt + 7.4722 * ttt2 + 0.007702 * ttt3 - 0.00005939 * ttt4) / 3600.0) * deg2rad
        lonmer = 0.0
        lonven = (181.979800853 + 58517.8156748 * ttt) * deg2rad
        lonear = 0.0
        lonmar = 0.0
        lonjup = 0.0
        lonsat = 0.0
        lonurn = 0.0
        lonnep = 0.0
        precrate = (1.39697137214 * ttt + 0.0003086 * ttt2) * deg2rad

    elif opt == '80':
        l = ((134.96340251 + (1717915923.2178 * ttt) / 3600.0) % 360.0 ) * deg2rad
        l1 = ((357.52910918 + (129596581.0481 * ttt) / 3600.0) % 360.0 ) * deg2rad
        f = ((93.27209062 + (1739527262.8478 * ttt) / 3600.0) % 360.0 ) * deg2rad
        d = ((297.85019547 + (1602961601.2090 * ttt) / 3600.0) % 360.0 ) * deg2rad
        omega = ((125.04455501 + (-6962890.5431 * ttt) / 3600.0) % 360.0 ) * deg2rad
        
        
        # l = ((((0.064) * ttt + 31.310) * ttt + 1717915922.6330) * ttt) / 3600.0 + 134.96298139;
        # l1 = ((((-0.012) * ttt - 0.577) * ttt + 129596581.2240) * ttt) / 3600.0 + 357.52772333;
        # f = ((((0.011) * ttt - 13.257) * ttt + 1739527263.1370) * ttt) / 3600.0 + 93.27191028;
        # d = ((((0.019) * ttt - 6.891) * ttt + 1602961601.3280) * ttt) / 3600.0 + 297.85036306;
        # omega = ((((0.008) * ttt + 7.455) * ttt - 6962890.5390) * ttt) / 3600.0 + 125.04452222;
            
            
        lonmer = (252.250905494 + 149472.6746358 * ttt) * deg2rad
        lonven = (181.979800853 + 58517.8156748 * ttt) * deg2rad
        lonear = (100.466448494 + 35999.3728521 * ttt) * deg2rad
        lonmar = (355.433274605 + 19140.299314 * ttt) * deg2rad
        lonjup = (34.351483900 + 3034.90567464 * ttt) * deg2rad
        lonsat = (50.0774713998 + 1222.11379404 * ttt) * deg2rad
        lonurn = (314.055005137 + 428.466998313 * ttt) * deg2rad
        lonnep = (304.348665499 + 218.486200208 * ttt) * deg2rad
        precrate = 0.0

    return l, l1, f, d, omega, lonmer, lonven, lonear, lonmar, lonjup, lonsat, lonurn, lonnep, precrate

# @njit
def nutation(ttt, ddpsi, ddeps):
    """
    Calculate the nutation transformation matrix.

    Parameters:
        ttt (float): Julian centuries of TT.
        ddpsi (float): Delta psi correction to GCRF in radians.
        ddeps (float): Delta eps correction to GCRF in radians.

    Returns:
        tuple: Nutation angle (deltapsi), true obliquity of the ecliptic (trueeps),
               mean obliquity of the ecliptic (meaneps), omega, and the transformation matrix (nut).
    """
    # iar80, rar80 = iau80in()  # Get IAU 1980 nutation theory coefficients


    ttt2 = ttt * ttt
    ttt3 = ttt2 * ttt

    meaneps = -46.8150 * ttt - 0.00059 * ttt2 + 0.001813 * ttt3 + 84381.448
    meaneps = (meaneps / 3600.0) % 360.0
    meaneps = meaneps * deg2rad

    l, l1, f, d, omega, _, _, _, _, _, _, _, _, _ = fundarg(ttt, '80')


    deltapsi = 0.0
    deltaeps = 0.0


    for i in range(105, -1, -1):
        # tempval = iar80[i, 0] * l + iar80[i, 1] * l1 + iar80[i, 2] * f + \
        #           iar80[i, 3] * d + iar80[i, 4] * omega
        tempval = 0.1
        # deltapsi += (rar80[i, 0] + rar80[i, 1] * ttt) * np.sin(tempval)
        # deltaeps += (rar80[i, 2] + rar80[i, 3] * ttt) * np.cos(tempval)

        deltapsi = 0
        deltaeps = 0
    
    if(deltapsi >= 0):
        deltapsi = (deltapsi + ddpsi) % (2.0 * np.pi)
    else:
        deltapsi
    deltaeps = ((deltaeps + ddeps) % (2.0 * np.pi)) - (2.0 * np.pi)
    
    trueeps = meaneps + deltaeps
    
    cospsi = np.cos(deltapsi)
    sinpsi = np.sin(deltapsi)
    coseps = np.cos(meaneps)
    sineps = np.sin(meaneps)
    costrueeps = np.cos(trueeps)
    sintrueeps = np.sin(trueeps)

    nut = np.zeros((3, 3))
    nut[0, 0] = cospsi
    nut[0, 1] = costrueeps * sinpsi
    nut[0, 2] = sintrueeps * sinpsi
    nut[1, 0] = -coseps * sinpsi
    nut[1, 1] = costrueeps * coseps * cospsi + sintrueeps * sineps
    nut[1, 2] = sintrueeps * coseps * cospsi - sineps * costrueeps
    nut[2, 0] = -sineps * sinpsi
    nut[2, 1] = costrueeps * sineps * cospsi - sintrueeps * coseps
    nut[2, 2] = sintrueeps * sineps * cospsi + costrueeps * coseps
    

    return deltapsi, trueeps, meaneps, omega, nut
