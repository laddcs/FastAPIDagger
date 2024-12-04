# -*- coding: utf-8 -*-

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
def BFC_2_eci(recef, vecef, aBFC, ttt, jdut1, lod, xp, yp, eqeterms, ddpsi, ddeps):
    # constastro()
    
    prec, psia, wa, ea, xa = precess(ttt, '80')
    deltapsi, trueeps, meaneps, omega, nut = nutation(ttt, ddpsi, ddeps)
    st, stdot = sidereal(jdut1, deltapsi, meaneps, omega, lod, eqeterms)
    
    pm = polarm(xp, yp, ttt, '80')

    
    thetasa = const.earthrot * (1.0 - lod / 86400.0)
    omegaearth = np.array([0, 0, thetasa])
    
    # apef = pm*aBFC
    # aeci = prec*nut*st*apef

    tmpmat = prec @ nut @ st



    rpef = pm @ recef
    reci = tmpmat @ rpef

    vpef = pm @ vecef
    temp = np.cross(omegaearth, rpef.T) #turn from column to row vectors for cross product
    veci = tmpmat @ (vpef + temp.T)

    apef = pm @ aBFC
    aeci = tmpmat @ apef

    aBFC_T = np.array([aBFC])
    # aeci = prec.dot(nut.dot(st.dot(( pm.dot(aBFC_T.T))))).T + np.cross(omegaearth,temp) + 2.0*np.cross(omegaearth,vpef)

    # aeci = prec @ nut @ st @ pm @ aBFC + np.cross(omegaearth,temp) + 2.0*np.cross(omegaearth,vpef)

    # c1 = np.cross(omegaearth, temp)
    # c2 = 2.0*np.cross(omegaearth, vpef.T)
    # aeci = tmpmat @ (pm @ aBFC + c1.T + c2.T)

    # aeci = prec*nut*st*( pm*aecef ) ... 
    #             + cross(omegaearth,temp) + 2.0*cross(omegaearth,vpef);
    
    return aeci