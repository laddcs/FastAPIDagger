
import sys
sys.path.insert(1, r'C:\Users\nheml\Repos\AMC')
#sys.path.insert(1, r'C:\Users\nheml\Repos\AMC\Python_Translation')

from Python_Translation.simAnneal.simulatedAnnealing_initialization import simulatedAnnealing_initialization
from Python_Translation.simAnneal.simulatedAnnealing_discrep import simulatedAnnealing_discrep
from Python_Translation.simAnneal.spmd_Single_Thread import spmd_Single_Thread 
from Python_Translation.simAnneal.total_discrepancy_Compute import total_discrepancy_compute
from Python_Translation.simAnneal.discrepancy_Compute import discrepancy_compute
from Python_Translation.WithinEpsilon import WithinEpsilon
import numpy as np
import math


#Case 0-2 are with 2 initial particles
#Case 3-5 are with 20 initial particles

#setup inputs for the tests
#discrepency runs after initialization so this unit test
#needs a bit of runup to get ready
#-----------------------------------------
counter = 1
eps = sys.float_info.epsilon
N = 1
in_dict = {
    'New_Sam_U': [
    [0.6],
    [0.7],
    #[0.6,0.6],
    #[0.7,0.7],
   # [0.6,0.6,0.6,0.6,0.6,0.6],
   # [0.7,0.7,0.7,0.7,0.7,0.7],
                  ],
    'Discrep': 0,
    'discr_ensmbl_p1': 0,
    'discr_ensmbl_p2': 0,
    'N': N,
    #'th_curr': [0.6,0.6,0.6,0.6,0.6,0.6],  #storing current candidate particles
    'T': 30, 
}
discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(in_dict['New_Sam_U'], in_dict['N'])
in_dict['Discrep'] = discrepancy_value
in_dict['discr_ensmbl_p1'] = discrep_p1 
in_dict['discr_ensmbl_p2'] = discrep_p2 

num_cores = 1

New_Uniform_Sample, discrep_1, discrep_2, Discrep = spmd_Single_Thread(in_dict, discrep_p1, discrep_p2 , N, num_cores)
#Verify size of output
assert (len(New_Uniform_Sample)) == N or (len(New_Uniform_Sample[0]) == N)
assert len(New_Uniform_Sample) == num_cores

Total_Uniform_Sample = np.vstack([in_dict['New_Sam_U'], New_Uniform_Sample] )
total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample, in_dict['N'])

assert WithinEpsilon(Discrep, total_discrepancy_value, eps * 10)
assert WithinEpsilon(discrep_1, total_discrep_p1, eps * 10)
assert WithinEpsilon(discrep_2, total_discrep_p2, eps * 10)

print('Passed Case: ' + str(counter) + '\n')
counter+=1



#Check that repeated runs work
num_cores = 1
in_dict['T'] = 30

New_Uniform_Sample, discrep_1, discrep_2, Discrep = spmd_Single_Thread(in_dict, discrep_p1, discrep_p2 , N, num_cores)
#Verify size of output
assert (len(New_Uniform_Sample)) == N or (len(New_Uniform_Sample[0]) == N)
assert len(New_Uniform_Sample) == num_cores

Total_Uniform_Sample = np.vstack([in_dict['New_Sam_U'], New_Uniform_Sample] )
total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample, in_dict['N'])

assert WithinEpsilon(Discrep, total_discrepancy_value, eps * 10)
#assert WithinEpsilon(discrep_1, total_discrep_p1, eps * 10)
#assert WithinEpsilon(discrep_2, total_discrep_p2, eps * 10)

print('Passed Case: ' + str(counter) + '\n')
counter+=1


#Increase number of cores by 1
num_cores = 2
in_dict['T'] = 30

New_Uniform_Sample, discrep_1, discrep_2, Discrep = spmd_Single_Thread(in_dict, discrep_p1, discrep_p2 , N, num_cores)
#Verify size of output
assert (len(New_Uniform_Sample)) == N or (len(New_Uniform_Sample[0]) == N)
assert len(New_Uniform_Sample) == num_cores

Total_Uniform_Sample = np.vstack([in_dict['New_Sam_U'], New_Uniform_Sample] )
total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample, in_dict['N'])

#Compute all but last additional particle to get marignal values
marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample[:-1], N)
marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Total_Uniform_Sample, N, marg_total_discrep_p1, marg_total_discrep_p2)

assert WithinEpsilon(Discrep, total_discrepancy_value, eps * 10)
assert WithinEpsilon(discrep_1, total_discrep_p1, eps * 10)
assert WithinEpsilon(discrep_2, total_discrep_p2, eps * 10)

print('Passed Case: ' + str(counter) + '\n')
counter+=1




#Many cores
num_cores = 3
in_dict['T'] = 30

New_Uniform_Sample, discrep_1, discrep_2, Discrep = spmd_Single_Thread(in_dict, discrep_p1, discrep_p2 , N, num_cores)
#Verify size of output
assert (len(New_Uniform_Sample)) == N or (len(New_Uniform_Sample[0]) == N)
assert len(New_Uniform_Sample) == num_cores

Total_Uniform_Sample = np.vstack([in_dict['New_Sam_U'], New_Uniform_Sample] )
total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample, in_dict['N'])

#Compute all but last additional particle to get marignal values
marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample[:-1], N)
marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Total_Uniform_Sample, N, marg_total_discrep_p1, marg_total_discrep_p2)

assert WithinEpsilon(Discrep, total_discrepancy_value, eps * 10)
assert WithinEpsilon(discrep_1, total_discrep_p1, eps * 10)
assert WithinEpsilon(discrep_2, total_discrep_p2, eps * 10)

print('Passed Case: ' + str(counter) + '\n')
counter+=1







##Many cores
num_cores = 5
in_dict['T'] = 30

New_Uniform_Sample, discrep_1, discrep_2, Discrep = spmd_Single_Thread(in_dict, discrep_p1, discrep_p2 , N, num_cores)
#Verify size of output
assert (len(New_Uniform_Sample)) == N or (len(New_Uniform_Sample[0]) == N)
assert len(New_Uniform_Sample) == num_cores

Total_Uniform_Sample = np.vstack([in_dict['New_Sam_U'], New_Uniform_Sample] )
total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample, in_dict['N'])

#Compute all but last additional particle to get marignal values
marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample[:-1], N)
marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Total_Uniform_Sample, N, marg_total_discrep_p1, marg_total_discrep_p2)

assert WithinEpsilon(Discrep, total_discrepancy_value, eps * math.pow(10,5))
assert WithinEpsilon(discrep_1, total_discrep_p1, eps * 10)
assert WithinEpsilon(discrep_2, total_discrep_p2, eps * 10)

print('Passed Case: ' + str(counter) + '\n')
counter+=1



##Many cores
num_cores = 6
in_dict['T'] = 30

New_Uniform_Sample, discrep_1, discrep_2, Discrep = spmd_Single_Thread(in_dict, discrep_p1, discrep_p2 , N, num_cores)
#Verify size of output
assert (len(New_Uniform_Sample)) == N or (len(New_Uniform_Sample[0]) == N)
assert len(New_Uniform_Sample) == num_cores

Total_Uniform_Sample = np.vstack([in_dict['New_Sam_U'], New_Uniform_Sample] )
total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample, in_dict['N'])

#Compute all but last additional particle to get marignal values
marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample[:-1], N)
marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Total_Uniform_Sample, N, marg_total_discrep_p1, marg_total_discrep_p2)

assert WithinEpsilon(Discrep, total_discrepancy_value, eps * 10)
assert WithinEpsilon(discrep_1, total_discrep_p1, eps * 10)
assert WithinEpsilon(discrep_2, total_discrep_p2, eps * 10)

print('Passed Case: ' + str(counter) + '\n')
counter+=1




num_cores = 10
in_dict['T'] = 30

New_Uniform_Sample, discrep_1, discrep_2, Discrep = spmd_Single_Thread(in_dict, discrep_p1, discrep_p2 , N, num_cores)
#Verify size of output
assert (len(New_Uniform_Sample)) == N or (len(New_Uniform_Sample[0]) == N)
assert len(New_Uniform_Sample) == num_cores

Total_Uniform_Sample = np.vstack([in_dict['New_Sam_U'], New_Uniform_Sample] )
total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample, in_dict['N'])

#Compute all but last additional particle to get marignal values
marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample[:-1], N)
marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Total_Uniform_Sample, N, marg_total_discrep_p1, marg_total_discrep_p2)

assert WithinEpsilon(Discrep, total_discrepancy_value, eps * 10)
assert WithinEpsilon(discrep_1, total_discrep_p1, eps * 10)
assert WithinEpsilon(discrep_2, total_discrep_p2, eps * 10)

print('Passed Case: ' + str(counter) + '\n')
counter+=1




num_cores = 50
in_dict['T'] = 30

New_Uniform_Sample, discrep_1, discrep_2, Discrep = spmd_Single_Thread(in_dict, discrep_p1, discrep_p2 , N, num_cores)
#Verify size of output
assert (len(New_Uniform_Sample)) == N or (len(New_Uniform_Sample[0]) == N)
assert len(New_Uniform_Sample) == num_cores

Total_Uniform_Sample = np.vstack([in_dict['New_Sam_U'], New_Uniform_Sample] )
total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample, in_dict['N'])

#Compute all but last additional particle to get marignal values
marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample[:-1], N)
marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Total_Uniform_Sample, N, marg_total_discrep_p1, marg_total_discrep_p2)

assert WithinEpsilon(Discrep, total_discrepancy_value, eps * 10)
assert WithinEpsilon(discrep_1, total_discrep_p1, eps * 10)
assert WithinEpsilon(discrep_2, total_discrep_p2, eps * 10)

print('Passed Case: ' + str(counter) + '\n')
counter+=1




#2 dimensions

num_cores = 3
in_dict['T'] = 30
N = 2
in_dict = {
    'New_Sam_U': [
    [0.6,0.6],
    [0.7,0.7],
   # [0.6,0.6,0.6,0.6,0.6,0.6],
   # [0.7,0.7,0.7,0.7,0.7,0.7],
                  ],
    'Discrep': 0,
    'discr_ensmbl_p1': 0,
    'discr_ensmbl_p2': 0,
    'N': N,
    #'th_curr': [0.6,0.6,0.6,0.6,0.6,0.6],  #storing current candidate particles
    'T': 30, 
}
discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(in_dict['New_Sam_U'], in_dict['N'])
in_dict['Discrep'] = discrepancy_value
in_dict['discr_ensmbl_p1'] = discrep_p1 
in_dict['discr_ensmbl_p2'] = discrep_p2 

New_Uniform_Sample, discrep_1, discrep_2, Discrep = spmd_Single_Thread(in_dict, discrep_p1, discrep_p2 , N, num_cores)
#Verify size of output
assert (len(New_Uniform_Sample)) == N or (len(New_Uniform_Sample[0]) == N)
assert len(New_Uniform_Sample) == num_cores

Total_Uniform_Sample = np.vstack([in_dict['New_Sam_U'], New_Uniform_Sample] )
total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample, in_dict['N'])

#Compute all but last additional particle to get marignal values
marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample[:-1], N)
marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Total_Uniform_Sample, N, marg_total_discrep_p1, marg_total_discrep_p2)

assert WithinEpsilon(Discrep, total_discrepancy_value, eps * 10)
assert WithinEpsilon(discrep_1, total_discrep_p1, eps * 10)
assert WithinEpsilon(discrep_2, total_discrep_p2, eps * 10)

print('Passed Case: ' + str(counter) + '\n')
counter+=1


#6 dimensions
num_cores = 3
in_dict['T'] = 30
N = 6
in_dict = {
    'New_Sam_U': [
    [0.6,0.6,0.6,0.6,0.6,0.6],
    [0.7,0.7,0.7,0.7,0.7,0.7],
                  ],
    'Discrep': 0,
    'discr_ensmbl_p1': 0,
    'discr_ensmbl_p2': 0,
    'N': N,
    #'th_curr': [0.6,0.6,0.6,0.6,0.6,0.6],  #storing current candidate particles
    'T': 30, 
}
discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(in_dict['New_Sam_U'], in_dict['N'])
in_dict['Discrep'] = discrepancy_value
in_dict['discr_ensmbl_p1'] = discrep_p1 
in_dict['discr_ensmbl_p2'] = discrep_p2 

New_Uniform_Sample, discrep_1, discrep_2, Discrep = spmd_Single_Thread(in_dict, discrep_p1, discrep_p2 , N, num_cores)
#Verify size of output
assert (len(New_Uniform_Sample)) == N or (len(New_Uniform_Sample[0]) == N)
assert len(New_Uniform_Sample) == num_cores

Total_Uniform_Sample = np.vstack([in_dict['New_Sam_U'], New_Uniform_Sample] )
total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample, in_dict['N'])

#Compute all but last additional particle to get marignal values
marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Total_Uniform_Sample[:-1], N)
marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Total_Uniform_Sample, N, marg_total_discrep_p1, marg_total_discrep_p2)

assert WithinEpsilon(Discrep, total_discrepancy_value, eps * 10)
assert WithinEpsilon(discrep_1, total_discrep_p1, eps * 10)
assert WithinEpsilon(discrep_2, total_discrep_p2, eps * 10)

print('Passed Case: ' + str(counter) + '\n')
counter+=1


print('Finished spmd single thread tests')
