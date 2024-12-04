import numpy as np
from scipy.integrate import solve_ivp
# from Python_Translation_orbital.Propagator import Propagator
from Python_Translation_orbital.Propagator import Propagate
from Python_Translation_orbital.AMC_Driver_dummy import AMC_Driver
from Python_Translation_orbital.Equation_of_Motion_Class import Equation_of_Motion_Class
# from Python_Translation_orbital.EOM import Orbital_EquationofMotion
from Python_Translation_orbital.Alt_prop_func_dummy import Alt_Prop_Func

from Python_Translation_orbital.TLE2cart import TLE_to_ECI
import time
import matplotlib.pyplot as plt
import sys
import logging

# Set up logging
logging.basicConfig(filename='amc_progress.log', level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
error_logger = logging.getLogger('ErrorLogger')
error_handler = logging.FileHandler('amc_error.log')
error_handler.setLevel(logging.ERROR)
error_handler.setFormatter(logging.Formatter('%(asctime)s - %(levelname)s - %(message)s'))
error_logger.addHandler(error_handler)

plt.close('all')

def QoI_func_dummy(particles):
    rx = np.transpose(np.array([particles[:,0]]))
    ry = np.transpose(np.array([particles[:,1]]))
    rz = np.transpose(np.array([particles[:,2]]))
    
    nx = np.mean(rx)
    ny = np.mean(ry)
    nz = np.mean(rz)
    rad_n = np.sqrt(nx**2 + ny**2 + nz**2)

    valb = np.append(rx, ry, axis=1)
    val = np.append(valb, rz, axis=1)


    return val 

#--------------------------------------------------------#`\
try:
    start = time.time()

    logging.info("Script started (new)")
     # Read TLE file from command line arguments
    if len(sys.argv) != 2:
        raise ValueError("Usage: python script.py <tle_file>")
    tle_file = sys.argv[1].split('/')[-1]
    logging.info(tle_file)

    param = {}
    param['cores'] = 3
    param['Initial_Ensamble_size'] = 100  # # of particles to start the simulation (user-defined input or set as a default, e.g., 10)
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
    Final_Time = 2400
    Number_Time_Steps = 200
    Number_Time_Steps = Number_Time_Steps+1

    param['time_vector'] = np.linspace(Initial_Time, Final_Time, Number_Time_Steps)
    # print(param['time_vector'])
    param['time_vector_len'] = len(param['time_vector'])
    param['Final_Time'] = Final_Time


    # ----- initial uncertainty: situational -----------------------------------


    r_I, v_I, year, month, day, hours, minutes, seconds = TLE_to_ECI(tle_file)
    print('r_I',r_I)
    print('v_I',v_I)
    mu = [r_I[0], r_I[1], r_I[2], v_I[0], v_I[1], v_I[2]]
    # Covar = [0.1**2, 0.1**2, 0.1**2, 0.01**2, 0.01**2, 0.01**2]; 
    Covar = [ 2, 2, 2, 0.005, 0.005, 0.005]
    param['Phase_Space_Inputs']['Distribution_Type'] = 'Normal'
    param['Phase_Space_Inputs']['Distribution_Parameters'] = [mu, Covar]
    param['AMC_Parameters']['ini_x'] = r_I[0]
    param['AMC_Parameters']['ini_y'] = r_I[1]
    param['AMC_Parameters']['ini_z'] = r_I[2]

    param['year'] = year
    param['day'] = day
    param['month'] = month
    param['hours'] = hours
    param['minutes'] = minutes
    param['seconds'] = seconds

    # --------------------------------------------------------------------------
    # Set parameters for equations of motion
    param['AMC_Parameters']['N'] = 6
    param['AMC_Parameters']['Dim_Noise'] = 0

    m = 1
    k = 1
    # mu = 3.986004418e5; 
    Harmonic_Equation_Object = Equation_of_Motion_Class
    # param['Equations_of_Motion'] = Orbital_EquationofMotion
    param['QoI_Func'] =  QoI_func_dummy

    # --------------------------------------------------------------------------
    # Set Propagator inputs
    # param['Propagator_Object'] = Propagator()
    param['Propagator_Inputs']['options'] = {'rtol': 1e-9, 'atol': 1e-10}
    # param['Propagator_Inputs']['Equations_of_Motion'] = param['Equations_of_Motion']
    param['Propagator_Inputs']['Track_First_Particle'] = True
    param['Plot_First_Particle'] = True

    # --------------------------------------------------------------------------
    # Ploting and excel document names

    param['dfnames'] = ['DF-3']
    param['qoinames'] = ['X position']
    param['statenames'] = ['X pos.', 'velocity']
    param['simulation_name'] = 'Harmonic_Oscilator'

    MC_Sample = AMC_Driver(param)

    logging.info("AMC Driver (new) completed")

    end = time.time()

    logging.info(f"New Code Time Elapsed: {end - start}")
    # print(end-start)
    print('Time Elapsed: ',end-start)
except Exception as e:
    error_logger.error(f"Error in script execution: {e}")
    raise