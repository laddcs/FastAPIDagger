import sys
sys.path.insert(1, r'C:\Users\nheml\Repos\AMC')
import numpy as np
from Python_Translation.simAnneal.discrepancy_Compute import discrepancy_compute
from Python_Translation.simAnneal.simulatedAnnealing_initialization import simulatedAnnealing_initialization
from Python_Translation.simAnneal.total_discrepancy_Compute import total_discrepancy_compute
from Python_Translation.WithinEpsilon import WithinEpsilon

eps = sys.float_info.epsilon
N = 6
in_ = {
 'New_Sam_U': [],
 #'New_Sam_U': [[0.6,0.6,0.6,0.6,0.6,0.6],[0.7,0.7,0.7,0.6,0.6,0.6]],
 'discr_ensmbl_p1': 0,
 'discr_ensmbl_p2': 0,
 'N': N,
 'Discrep': 0,
 }

Current_Ensamble = in_ ['New_Sam_U']
total_discrepency_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Current_Ensamble, N)
in_['Discrep'] = total_discrepency_value
in_['discr_ensmbl_p1'] = total_discrep_p1
in_['discr_ensmbl_p2'] = total_discrep_p2


idx = 0
out = simulatedAnnealing_initialization(in_,idx)

#Current_Ensamble = out['Uniform_Sample'] 
Current_Ensamble = np.vstack([in_['New_Sam_U'], out['Uniform_Sample'] ])
discrepency_value, discrep_p1, discrep_p2 = discrepancy_compute(Current_Ensamble, N, in_['discr_ensmbl_p1'], in_['discr_ensmbl_p2'])
#discrepency_value, discrep_p1, discrep_p2 = discrepancy_compute(Current_Ensamble, N, 0,0)
total_discrepency_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Current_Ensamble, N)


assert total_discrepency_value == discrepency_value
#not expected to match
#assert total_discrep_p1 == discrep_p1
#assert total_discrep_p2 == discrep_p2
assert out['discr_ensmbl_p1'] == in_['discr_ensmbl_p1'] + discrep_p1
assert out['discr_ensmbl_p2'] == in_['discr_ensmbl_p2'] + discrep_p2
assert WithinEpsilon(out['Discrep'], discrepency_value, eps*1000)
assert WithinEpsilon(out['Discrep'], out['LSC'], eps*1000)

assert len(out['Uniform_Sample'][0]) == N
assert len(Current_Ensamble) == out['NSAM']

print("Passed Test 1")




#previous discrepancy, idx = 1
in_['New_Sam_U'] = out['Uniform_Sample']
in_['discr_ensmbl_p1'] = out['discr_ensmbl_p1']
in_['discr_ensmbl_p2'] = out['discr_ensmbl_p2']
in_['N'] = N
in_['Discrep'] = out['Discrep']

#bump index for next case
idx = 1

out = simulatedAnnealing_initialization(in_, idx)

Current_Ensamble = np.vstack([in_['New_Sam_U'], out['Uniform_Sample'] ])

# check correct number of dimensions of output
assert len(out['Uniform_Sample'][0]) == N
# check size of ensemble
assert len(Current_Ensamble) == out['NSAM']

# test discrepancy values
discrepency_value, discrep_p1, discrep_p2 = discrepancy_compute(Current_Ensamble, N, in_['discr_ensmbl_p1'], in_['discr_ensmbl_p2'])
assert out['discrp_p1_curr'] ==  discrep_p1
assert out['discrp_p2_curr'] ==  discrep_p2
assert out['Discrep'] == discrepency_value
assert out['Discrep'] == out['LSC']

assert out['discr_ensmbl_p1'] == in_['discr_ensmbl_p1'] + discrep_p1
assert out['discr_ensmbl_p2'] == in_['discr_ensmbl_p2'] + discrep_p2

# check that components of discrepancy are passed through correctly
assert out['discr_ensmbl_p1'] == in_['discr_ensmbl_p1'] + out['discrp_p1_curr']
assert out['discr_ensmbl_p2'] == in_['discr_ensmbl_p2'] + out['discrp_p2_curr']
print("Passed Test 2")






# previous discrepancy, idx = 2


#Note that for the 3rd particle we need additional input dicitonary data besides just the most recent particle
#we also nee dthe previously added particles that weren't part of the uniform sample
in_['New_Sam_U'] = np.vstack( [ in_['New_Sam_U'], out['Uniform_Sample'] ] )

in_['discr_ensmbl_p1'] = out['discr_ensmbl_p1']
in_['discr_ensmbl_p2'] = out['discr_ensmbl_p2']
in_['N'] = N
in_['Discrep'] = out['Discrep']
idx = 2
out = simulatedAnnealing_initialization(in_, idx)

# check correct number of dimensions of output
assert len(out['Uniform_Sample'][0]) == N

# check size of ensemble
Current_Ensamble = np.vstack([in_['New_Sam_U'], out['Uniform_Sample'] ])
assert len(Current_Ensamble) == out['NSAM']  


# test discrepancy values
discrepency_value, discrep_p1, discrep_p2 = discrepancy_compute(Current_Ensamble, N, in_['discr_ensmbl_p1'], in_['discr_ensmbl_p2'])

assert out['discrp_p1_curr'] ==  discrep_p1
assert out['discrp_p2_curr'] ==  discrep_p2

assert WithinEpsilon(out['Discrep'], out['LSC'], eps*1000)
assert WithinEpsilon(out['Discrep'], discrepency_value, eps*1000)

assert out['discr_ensmbl_p1'] == in_['discr_ensmbl_p1'] + discrep_p1
assert out['discr_ensmbl_p2'] == in_['discr_ensmbl_p2'] + discrep_p2

# check that components of discrepancy are passed through correctly
assert out['discr_ensmbl_p1'] == in_['discr_ensmbl_p1'] + out['discrp_p1_curr']
assert out['discr_ensmbl_p2'] == in_['discr_ensmbl_p2'] + out['discrp_p2_curr']



print("Passed Test 3")

print('Finished simAnnealing_initialization tests')



#TODO: Make the above 3 into a loop below for larger sizes (say 100)
