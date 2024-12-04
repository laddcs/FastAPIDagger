import numpy as np
from scipy.integrate import odeint
from Python_Translation.Particle_Addition_Common import Particle_Addition_Common
from Python_Translation.Propagator import Propagator
Current_time_index = 0
time_vector = np.linspace(0,10,10)
Initial_Sample = np.array([[0,1], [0.1,1.1], [0.2,1.2]])  #3 particles
Monte_Carlo_Sample = {}
Monte_Carlo_Sample["Initial_Sample"] = Initial_Sample
Monte_Carlo_Sample["Initial_Ensamble"] = Initial_Sample
Monte_Carlo_Sample["Propagated_Particles"] = np.zeros_like(Initial_Sample)
Monte_Carlo_Sample["Discrep_vals"] = {'Discrepency':0,'Part_1':0,'Part_2':0}
Monte_Carlo_Sample["Accuracy"] = 0
Monte_Carlo_Sample["QoI"] = np.zeros((Initial_Sample.shape[0], 1))


Monte_Carlo_Sample = [Monte_Carlo_Sample]

Removed_Particles = {}
Removed_Particles['Propagated_Particles'] = []
Removed_Particles['Initial_Particles']    = []
Removed_Particles['Propagated_Time']      = []
def Alt_funciton(t, x):
    # x' = x
    return x
args = []
Propagator_Object = Propagator(args)
Propagator_Inputs = [] #no need for generic funciton defined here

def QoI_Func(x):
    return x[:,0]

Phase_Space_Inputs = []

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

#Within accuracy bounds, no particles are added
out = Particle_Addition_Common(Current_time_index, time_vector, Monte_Carlo_Sample, Removed_Particles, Propagator_Object, Propagator_Inputs, QoI_Func, Phase_Space_Inputs, AMC_Parameters)

#accuracy too low, adds particles
#accuracy too high, remove particles

print("Finished Particle Addition Common unit tests")
