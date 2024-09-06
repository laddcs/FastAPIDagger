#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 13:02:43 2024

@author: abhi
"""
import numpy as np
import matplotlib.pyplot as plt
from pyatmos import coesa76
# coesa76_geom = coesa76([0,20,40,60,80]) # geometric altitudes by default
# print(coesa76_geom.rho) # [kg/m^3]
# print(coesa76_geom.T) # [K]
# print(coesa76_geom.P) # [Pa]

rho = []
temp = []
# n = 3
t = np.linspace(0, 1000, 1001)
# aa = np.zeros(len(t), n)
for i in range(0, len(t)):
    # print(t[i])
    ab = coesa76(t[i]) 
    temp = np.append(temp, ab.T)
    rho = np.append(rho, ab.rho)
    # print(aa)
    # print('ab.rho', ab.rho)
    
    
# plt.plot(t, aa[:], label='Density')
# plt.plot(aa[:], t, label='Density')
# plt.xlabel('Density')
# plt.ylabel('Altitude')
# # set_xscale("log")
# plt.legend()
# plt.grid(True)
# plt.show()


# fig1 = plt.figure(1)
fig1, ax1 = plt.subplots(1)
# ax1 = fig1.subplot('111')
ax1.plot(rho[:], t, '.-',label='Density')
ax1.set_title('Density')
ax1.set_xlabel('Density')
ax1.set_ylabel('Altitude')
ax1.set_xscale("log")
ax1.grid(True)

# fig2 = plt.figure(2)
# ax2 = fig2.subplot('111')
fig2, ax2 = plt.subplots(1)
ax2.plot(temp[:], t, label='Temperature')
ax2.set_title('Temperature')
ax2.set_xlabel('Temperature')
ax2.set_ylabel('Altitude')
ax2.grid(True)
    

from astropy import units as u

from matplotlib import pyplot as plt
import numpy as np

from poliastro.earth.atmosphere import COESA62, COESA76
coesa76 = COESA76()


alt_span = np.linspace(0, 1000, 101) * u.km
T_span = np.array([]) * u.K
p_span = np.array([]) * u.Pa
rho_span = np.array([]) * u.kg / u.m**3

# We solve for each property at given altitude
for alt in alt_span:
    T, p, rho = coesa76.properties(alt)
    T_span = np.append(T_span, T)
    p_span = np.append(p_span, p.to(u.Pa))
    rho_span = np.append(rho_span, rho)
    
ax1.plot(rho_span[:], alt_span, label='Density')