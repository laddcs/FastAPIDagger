# -*- coding: utf-8 -*-
"""
Created on Wed Jun  5 14:17:04 2024

@author: abhij
"""

import sys
import os
sys.path.append(os.path.abspath("Python_Translation_orbital/eci_2_ecef"))
from precession import precess
from nutation import nutation
from sidereal import sidereal
from polarm import polarm 
import const
import numpy as np
from numba import njit 


# @njit
def eci_2_ecef(reci, veci, ttt, jdut1, lod, xp, yp, eqeterms, ddpsi, ddeps):
    # constastro()
    
    prec, psia, wa, ea, xa = precess(ttt, '80')
    deltapsi, trueeps, meaneps, omega, nut = nutation(ttt, ddpsi, ddeps)
    st, stdot = sidereal(jdut1, deltapsi, meaneps, omega, lod, eqeterms)
    
    pm = polarm(xp, yp, ttt, '80')

    
    thetasa = const.earthrot * (1.0 - lod / 86400.0)
    omegaearth = np.array([0, 0, thetasa])
    
    rpef = np.dot(st.T, np.dot(nut.T, np.dot(prec.T, reci)))
    recef = np.dot(pm.T, rpef)
    
    vpef = np.dot(st.T, np.dot(nut.T, np.dot(prec.T, veci))) - np.cross(omegaearth, rpef)
    vecef = np.dot(pm.T, vpef)
    
    # temp = np.cross(omegaearth, rpef)
    # aecef = np.dot(pm.T, (np.dot(st.T, np.dot(nut.T, np.dot(prec.T, aeci))) - np.cross(omegaearth, temp) - 2.0 * np.cross(omegaearth, vpef)))
    
    return recef, vecef