# -*- coding: utf-8 -*-
"""
Created on Mon Jun  3 14:38:00 2024

@author: abhij
"""
import sys
import os
sys.path.append(os.path.abspath("Python_Translation_orbital"))
from Python_Translation_orbital.precession import precess
from Python_Translation_orbital.nutation import nutation
from Python_Translation_orbital.sidereal import sidereal
from Python_Translation_orbital.polarm import polarm 
import const
import numpy as np


def eci_2_ecef(reci, veci, aeci, ttt, jdut1, lod, xp, yp, eqeterms, ddpsi, ddeps):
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
    
    temp = np.cross(omegaearth, rpef)
    aecef = np.dot(pm.T, (np.dot(st.T, np.dot(nut.T, np.dot(prec.T, aeci))) - np.cross(omegaearth, temp) - 2.0 * np.cross(omegaearth, vpef)))
    
    return recef, vecef, aecef

# Example usage
# reci = np.array([-4929.90819613911, 3602.49541769384, 2917.57518037652])  # Replace with actual ECI position vector
# reci = np.array([4695.22587417, -1658.98249776, -4635.93888635])
reci = np.array([4779.51906404, -1549.34453537, -4555.5562159])
veci = np.array([-4.16895799090295, -6.41617189342332, 0.844536164264265])  # Replace with actual ECI velocity vector

# reci = np.array([495.61697305, 4654.97521716, 4918.12363105])
# veci = np.array([-7.10769416, -1.68671385, 2.30908269])

aeci = np.array([0, 0, 1])  # Replace with actual ECI acceleration vector
# ttt = 0.1  # Julian centuries of TT
jdutco = 2460463.5; #---ISS
jdut1 = jdutco;
            
ttt = (jdut1-2451545.0)/36525.0;
jdut1 = jdut1  # Julian date of UT1
lod  =  0.0015563;  # Excess length of day in seconds
xp   = -0.140682 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
yp   =  0.333309 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
eqeterms = 2  # Terms for ast calculation
ddpsi = 0.0001  # Delta psi correction to GCRF in radians
ddeps = 0.0001  # Delta eps correction to GCRF in radians

conv = const.pi / (180.0*3600.0);
ddpsi = -0.052195 * conv; #" to rad
ddeps = -0.003875 * conv;
# print('ddpsiddpsi ', ddpsiddpsi)
# print('ddepsddeps ', ddepsddeps)

recef, vecef, aecef = eci_2_ecef(reci, veci, aeci, ttt, jdut1, lod, xp, yp, eqeterms, ddpsi, ddeps)
print("Position in ECEF:", recef)
print("Velocity in ECEF:", vecef)
print("Acceleration in ECEF:", aecef)