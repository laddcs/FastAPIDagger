import sys
sys.path.insert(1, r'C:\Users\nheml\Repos\AMC')
import numpy as np
from scipy.integrate import odeint
from Python_Translation.Propagator import Propagator
from Python_Translation.lhsu import lhsu
from Python_Translation.Phase_Space_Map import Phase_Space_Map 
from Python_Translation.RMSBootstrapSTD import RMSBootstrapSTD 
from Python_Translation.Particle_Addition_Common import Particle_Addition_Common

from Python_Unit_tests import lhsu_test
from Python_Unit_tests import Phase_Space_Map_test 
from Python_Unit_tests import BootStrapMean_test #Need to rename to match og file name
from Python_Unit_tests import Particle_Addition_Common_test



xmin = 0
xmax = 1
nsample = 3

Initial_Sample = lhsu(xmin, xmax, nsample)

Distribution_Type = 'Normal'
mu = [0]
Covar = [ 0.1**2 ]
Distribution_Parameters = [mu, Covar]


Phase_Space_Particles = Phase_Space_Map(Initial_Sample , Distribution_Type, Distribution_Parameters)


Num_resample_bootstrap = 50
Acc = RMSBootstrapSTD(Phase_Space_Particles, Num_resample_bootstrap)

#Setup MC and time components
Phase_Space_Inputs = [Distribution_Type, Distribution_Parameters]
Current_time_index = 1
time_vector = np.linspace(0,10,10)
Monte_Carlo_Sample = {}
Monte_Carlo_Sample["Initial_Sample"] = Initial_Sample
Monte_Carlo_Sample["Initial_Ensamble"] = Phase_Space_Particles 
Monte_Carlo_Sample["Propagated_Particles"] = np.zeros_like(Initial_Sample)

#We don't care about discrepency here
Monte_Carlo_Sample["Discrep_vals"] = {'Discrepency':0,'Part_1':0,'Part_2':0}
Monte_Carlo_Sample["Accuracy"] = Acc
Monte_Carlo_Sample["QoI"] = np.zeros((Initial_Sample.shape[0], 1))
Monte_Carlo_Sample = [Monte_Carlo_Sample]

Removed_Particles = {}

def Alt_funciton(t, x):
    # x' = x
    return x
def QoI_Func(x):
    return x[:,0]

args = []
Propagator_Object = Propagator(args)
Propagator_Inputs = [] #no need for generic funciton defined here


AMC_Parameters = {
    "cores": 3,
    "N": 2,
    "Number_Resample_Bootstrap": 10,           #number of bootstrap resamples
    "Accuracy_check_frequency": 10,
    "Accuracy_Percent_Bound": 0.5, #percentage error bound
    "Accuracy_Upper_Bound": 0.05,
    "Accuracy_Lower_Bound": 0.0,
    'Dim_Noise':0
}


out = Particle_Addition_Common(Current_time_index, time_vector, Monte_Carlo_Sample, Removed_Particles, Propagator_Object, Propagator_Inputs, QoI_Func, Phase_Space_Inputs, AMC_Parameters)
print("Finished Case 1")

print("Finished Initial Ensamble Block tests")



