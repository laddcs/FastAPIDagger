
import sys
sys.path.insert(1, r'C:\Users\nheml\Repos\AMC')

from scipy.stats import chi2, norm, f, skewnorm
from Python_Translation.Phase_Space_Map import Phase_Space_Map
import numpy as np
#Distributions with 1-4 parameters in 1 dimension
#Distributions with 1 parameters
#Distributions with 1 parameter
Distribution_Type = 'Chisquare'
chi = [1]
Distribution_Parameters = np.array([chi])
Particles = np.array([0.1, 0.2, 0.3, 0.4, 0.8 ])
Phase_Space_Particles = Phase_Space_Map(Particles, Distribution_Type, Distribution_Parameters)
assert( Particles.shape[0] == Phase_Space_Particles.shape[0] )
print("Passed test1")
#Distributions with 2 parameters
Distribution_Type = 'Normal'
mu = [0]
Covar = [ 0.1**2 ]
Distribution_Parameters = [mu, Covar]
Phase_Space_Particles = Phase_Space_Map( Particles, Distribution_Type, Distribution_Parameters)
assert( Particles.shape[0] == Phase_Space_Particles.shape[0] )
print("Passed test2")
#Distributions with 3 parameters
Distribution_Type = 'Noncentral F'
nu_1 = [0.1]
nu_2 = [ 0.12 ]
del_ = [ 0.13 ]
Distribution_Parameters = np.array([nu_1, nu_2, del_])
Phase_Space_Particles = Phase_Space_Map( Particles, Distribution_Type, Distribution_Parameters)
assert( Particles.shape[0] == Phase_Space_Particles.shape[0] )

#Distributions with 4 parameters
Distribution_Type = 'Stable'
nu_1 = [0.1]
nu_2 = [ 0.12 ]
del_1 = [ 0.13 ]
del_2 = [ 0.1**4 ]
Distribution_Parameters = [nu_1, nu_2, del_1, del_2]
Phase_Space_Particles = Phase_Space_Map( Particles, Distribution_Type, Distribution_Parameters)

assert( Particles.shape[0] == Phase_Space_Particles.shape[0] )

#map with few dimensions n = 1
Distribution_Type = 'Normal'
mu = [0]
Covar = [ 0.1**2]
Distribution_Parameters = [mu, Covar]
Particles = np.array([0.1, 0.2, 0.3, 0.4, 0.8 ])
Phase_Space_Particles = Phase_Space_Map( Particles, Distribution_Type, Distribution_Parameters)

assert( Particles.shape[0] == Phase_Space_Particles.shape[0] )

#map with few dimensions n = 2
Distribution_Type = 'Normal'
mu = [0,1]
Covar = [ 0.12, 0.12 ]
Distribution_Parameters = [mu, Covar]
Particles = np.array([[0.1, 0.2], [0.3, 0.4], [0.8, 0.9] ])
Phase_Space_Particles = Phase_Space_Map( Particles, Distribution_Type, Distribution_Parameters)
assert( Particles.shape[0] == Phase_Space_Particles.shape[0] )
assert( Particles.shape[1] == Phase_Space_Particles.shape[1] )
#map with few dimensions  n = 3
Distribution_Type = 'Normal'
mu = [0,1,2]
Covar = [ 0.1**2, 0.1**2, 0.1**2  ]
Distribution_Parameters = [mu,Covar]
Particles = np.array([ [0.1, 0.2, 0.3], [0.4, 0.8, 0.9] ])
Phase_Space_Particles = Phase_Space_Map( Particles, Distribution_Type, Distribution_Parameters)

assert Particles.shape[0] == Phase_Space_Particles.shape[0]
assert Particles.shape[1] == Phase_Space_Particles.shape[1]

#map with many dimensions
Distribution_Type = 'Normal'
mu = [0,1,2,3,4]
Covar = [ 0.1**2, 0.1**2, 0.1**2, 0.1**2, 0.1**2  ]
Distribution_Parameters = [mu,Covar]
Particles = np.array([0.1, 0.2, 0.3, 0.4, 0.8])
Phase_Space_Particles = Phase_Space_Map( Particles, Distribution_Type, Distribution_Parameters)
assert Particles.shape[0] == Phase_Space_Particles.shape[0]
#assert Particles.shape[1] == Phase_Space_Particles.shape[1]

#map with many particles 10,000
mu = [0]
Covar = [ 0.1**2]
Distribution_Parameters = [mu,Covar]
Particles = np.linspace(0,1, 10000)
Phase_Space_Particles = Phase_Space_Map( Particles, Distribution_Type, Distribution_Parameters)

assert Particles.shape[0] == Phase_Space_Particles.shape[0]
#assert Particles.shape[1] == Phase_Space_Particles.shape[1]

print("Finished Phase Space Map tests")