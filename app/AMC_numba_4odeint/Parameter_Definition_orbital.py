import numpy as np
from scipy.integrate import solve_ivp
from Python_Translation_orbital.Propagator import Propagate
from Python_Translation_orbital.AMC_Core import AMC_Core_Routine
from Python_Translation_orbital.TLE2cart import TLE_to_ECI
from Python_Translation_orbital.rv2coe import rv2coe
import time
import matplotlib.pyplot as plt

plt.close('all')

def QoI_func(particles):
    rx = np.transpose(np.array([particles[:,0]]))
    ry = np.transpose(np.array([particles[:,1]]))
    rz = np.transpose(np.array([particles[:,2]]))
    
    valb = np.append(rx, ry, axis=1)
    val = np.append(valb, rz, axis=1)
    return val 

#--------------------------------------------------------#

start = time.time()


param = {}
param['cores'] = 3
param['Initial_Ensamble_size'] = 30*2  # # of particles to start the simulation (user-defined input or set as a default, e.g., 10)
param['AMC_Parameters'] = {}
param['Phase_Space_Inputs']  = {}
param['Propagator_Inputs'] = {}
param['AMC_Parameters']['Number_Resample_Bootstrap'] = 1000  # number of bootstrap resamples
param['AMC_Parameters']['Accuracy_check_frequency'] = 10  # number of particles added before the accuracy is checked
# ----- accuracy bounds: situational ---------------------------------------
param['AMC_Parameters']['Accuracy_Percent_Bound'] = 1e12  # percentage error bound
param['AMC_Parameters']['Accuracy_Upper_Bound'] = 0.5
# param['AMC_Parameters']['Accuracy_Upper_Bound'] = 0.002
param['AMC_Parameters']['Accuracy_Lower_Bound'] = 0.0
param['AMC_Parameters']['cores'] = 3

# ----- propagation time: units seconds--------------------------------
Initial_Time = 0
# Final_Time = 60*60*1.1  # 10 pi
Final_Time = 2600  # 
Number_Time_Steps = 100*1
Number_Time_Steps = Number_Time_Steps+1

param['time_vector'] = np.linspace(Initial_Time, Final_Time, Number_Time_Steps)
# print(param['time_vector'])
param['time_vector_len'] = len(param['time_vector'])
param['Final_Time'] = Final_Time


# ----- initial uncertainty: situational -----------------------------------


r_I, v_I, year, month, day, hours, minutes, seconds, BC = TLE_to_ECI()
print('r_I',r_I)
print('v_I',v_I)
mu = 398600.4415    
# p_ini, a_ini, ecc_ini, incl_ini, RAAN_ini, argp_ini, nu_ini, m, arglat_ini, truelon, lonper = rv2coe(r_I, v_I, mu)
# print('p: ', p_ini)
# print('a: ', a_ini)
# print('ecc: ', ecc_ini)
# print('incl: ', incl_ini)
# print('raan: ', RAAN_ini)
# print('argp: ', argp_ini)
# print('nu_ini: ', nu_ini)
# print('truelon: ', truelon)

# # param['arglat'] = arglat
# param['truelon'] = truelon
# param['lonper'] = lonper
# p, a_ini, ecc_ini, incl_ini, RAAN_ini, argp_ini, nu_ini, m, arglat, truelon, lonper = rv2coe(recii, vecii, mu)

# mukp = [p_ini, ecc_ini, incl_ini, RAAN_ini, argp_ini, nu_ini, arglat_ini]
# Covarkp = [10, 0.0001, 0.001, 0.1**2, 0.1**2, 0.1, 0.01]; 

mu = [r_I[0], r_I[1], r_I[2], v_I[0], v_I[1], v_I[2]]
# Covar = [0.1**2, 0.1**2, 0.1**2, 0.01**2, 0.01**2, 0.01**2]; 
Covar = [ 0.1, 0.1, 0.1, 0.000005, 0.000005, 0.000005]

param['Phase_Space_Inputs']['Distribution_Type'] = 'Normal'
param['Phase_Space_Inputs']['Distribution_Parameters'] = [mu, Covar]
# param['Phase_Space_Inputs']['Distribution_Parameterskp'] = [mukp, Covarkp]
param['AMC_Parameters']['ini_x'] = r_I[0]
param['AMC_Parameters']['ini_y'] = r_I[1]
param['AMC_Parameters']['ini_z'] = r_I[2]

print('year: ', year)
print('day: ', day)
print('month: ', month)
print('hours: ', hours)
print('minutes: ', minutes)
print('seconds: ', seconds)

param['year'] = year
param['day'] = day
param['month'] = month
param['hours'] = hours
param['minutes'] = minutes
param['seconds'] = seconds
param['BC'] = BC

# --------------------------------------------------------------------------
 # Set parameters for equations of motion
param['AMC_Parameters']['N'] = 6
param['AMC_Parameters']['Dim_Noise'] = 0

m = 1
k = 1
# mu = 3.986004418e5; 
param['QoI_Func'] =  QoI_func

# --------------------------------------------------------------------------
# Set Propagator inputs
param['Propagator_Inputs']['options'] = {'rtol': 1e-9, 'atol': 1e-10}
param['Propagator_Inputs']['Track_First_Particle'] = True
param['Plot_First_Particle'] = True

# --------------------------------------------------------------------------
# Ploting and excel document names

param['dfnames'] = ['DF-3']
param['qoinames'] = ['X position']
param['statenames'] = ['X pos.', 'velocity']
param['simulation_name'] = 'Harmonic_Oscilator'

MC_Sample = AMC_Core_Routine(param)


end = time.time()

# print(end-start)
print('Time Elapsed: ',end-start)