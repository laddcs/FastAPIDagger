import numpy as np
from scipy.integrate import solve_ivp
# from Common.Harmonic_Equation_Object import Harmonic_Equation_Object
from Python_Translation.Propagator import Propagator
from Python_Translation.AMC_Driver_dummy import AMC_Driver
from Python_Translation.Equation_of_Motion_Class import Equation_of_Motion_Class
from Python_Unit_tests.Propagator_test import Harmonic_EquationofMotion
from Python_Translation.Alt_prop_func_dummy import Alt_Prop_Func
def QoI_func_dummy(particles):
    return particles[:, 0]
param = {}
param['cores'] = 3
param['Initial_Ensamble_size'] = 100  # # of particles to start the simulation (user-defined input or set as a default, e.g., 10)
param['AMC_Parameters'] = {}
param['Phase_Space_Inputs'] = {}
param['Propagator_Inputs'] = {}
param['AMC_Parameters']['Number_Resample_Bootstrap'] = 100  # number of bootstrap resamples
param['AMC_Parameters']['Accuracy_check_frequency'] = 2  # number of particles added before the accuracy is checked
# ----- accuracy bounds: situational ---------------------------------------
param['AMC_Parameters']['Accuracy_Percent_Bound'] = 1e12  # percentage error bound
param['AMC_Parameters']['Accuracy_Upper_Bound'] = 2e-4
param['AMC_Parameters']['Accuracy_Lower_Bound'] = 0.0
param['AMC_Parameters']['cores'] = 3
# ----- propagation time: units seconds--------------------------------
Initial_Time = 0
Final_Time = 31.459  # 10 pi
Number_Time_Steps = 10

param['time_vector'] = np.linspace(Initial_Time, Final_Time, Number_Time_Steps)
print(param['time_vector'])
param['time_vector_len'] = len(param['time_vector'])
# ----- initial uncertainty: situational -----------------------------------
mu = [0, 1]
Covar = [0.1 ** 2, 0.1 ** 2]
param['Phase_Space_Inputs']['Distribution_Type'] = 'Normal'
param['Phase_Space_Inputs']['Distribution_Parameters'] = [mu, Covar]
# --------------------------------------------------------------------------
# Set parameters for equations of motion
param['AMC_Parameters']['N'] = 2
param['AMC_Parameters']['Dim_Noise'] = 0

m = 1
k = 1
#Harmonic_Equation_Object = Harmonic_Equation_Object(k, m)
Harmonic_Equation_Object = Equation_of_Motion_Class
param['Equations_of_Motion'] = Harmonic_EquationofMotion
param['QoI_Func'] =  QoI_func_dummy
# --------------------------------------------------------------------------
# Set Propagator inputs
#param['Propagator_Object'] = Propagator(False,Alt_Prop_Func)
param['Propagator_Object'] = Propagator()
param['Propagator_Inputs']['options'] = {'rtol': 1e-9, 'atol': 1e-10}
param['Propagator_Inputs']['Equations_of_Motion'] = param['Equations_of_Motion']
param['Propagator_Inputs']['Track_First_Particle'] = True
param['Plot_First_Particle'] = True

# --------------------------------------------------------------------------
# Ploting and excel document names

param['dfnames'] = ['DF-3']
param['qoinames'] = ['X position']
param['statenames'] = ['X pos.', 'velocity']
param['simulation_name'] = 'Harmonic_Oscilator'

MC_Sample = AMC_Driver(param)
