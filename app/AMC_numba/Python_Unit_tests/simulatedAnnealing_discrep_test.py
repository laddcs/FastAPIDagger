
import sys
sys.path.insert(1, r'C:\Users\nheml\Repos\AMC')
#sys.path.insert(1, r'C:\Users\nheml\Repos\AMC\Python_Translation')

from Python_Translation.simAnneal.simulatedAnnealing_initialization import simulatedAnnealing_initialization
from Python_Translation.simAnneal.simulatedAnnealing_discrep import simulatedAnnealing_discrep
from Python_Translation.simAnneal.total_discrepancy_Compute import total_discrepancy_compute
from Python_Translation.simAnneal.discrepancy_Compute import discrepancy_compute
from Python_Translation.WithinEpsilon import WithinEpsilon
import numpy as np


#Case 0-2 are with 2 initial particles
#Case 3-5 are with 20 initial particles

#setup inputs for the tests
#discrepency runs after initialization so this unit test
#needs a bit of runup to get ready
#-----------------------------------------
eps = sys.float_info.epsilon
N = 6
in_dict = {
    'New_sam_U': [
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
discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(in_dict['New_sam_U'], in_dict['N'])
in_dict['Discrep'] = discrepancy_value
in_dict['discr_ensmbl_p1'] = discrep_p1 
in_dict['discr_ensmbl_p2'] = discrep_p2 


init = in_dict.copy()  # in_dict is used later
fake_cores = 3
msg = [ { 'Uniform_Sample':  [],
    'discrp_p1_curr': [],
    'discrp_p2_curr': [],
    'T': 0 }
     for i in range(fake_cores)
     ]


Running_Sample = []
for jj in range(fake_cores):
    Initialization_Output = simulatedAnnealing_initialization(init, jj)

    if jj==0:
        Discrep_Sample = init['New_sam_U']
    else:
        Discrep_Sample = np.vstack([init['New_sam_U'], Running_Sample] )

    discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(Discrep_Sample, in_dict['N'])
    #You need the running total of updated particles for the jth core
    if jj==0:
        Running_Sample =  Initialization_Output['Uniform_Sample']
    else:
        Running_Sample = np.vstack([Running_Sample, Initialization_Output['Uniform_Sample']] )
    
    msg[jj]['Uniform_Sample']   = Running_Sample
    msg[jj]['discrp_p1_curr']   = discrep_p1
    msg[jj]['discrp_p2_curr']   = discrep_p2
    msg[jj]['T']                = Initialization_Output['T']


#---------------------------------------
#Finished setting up
print('Finished setting up cluster of tests\n')
#---------------------------------------


previous_ensamble_size = len(in_dict['New_sam_U'])
for j in range(fake_cores):

    out = simulatedAnnealing_discrep(in_dict, j, msg[j])

    #After the jth core runs we will have j+1 many particles
    Ensemble = np.empty((j+1+previous_ensamble_size , N))

#3 sources of particles in the current ensamble
#1 Given by the in_ values
    Ensemble[:previous_ensamble_size ] = in_dict['New_sam_U'] 
#2 Given by the previous cores 
    for k in range(j):
        Ensemble[ k+previous_ensamble_size ] = msg[j]['Uniform_Sample'][k]
#3 the final core's single particle
    Ensemble[-1] = out['Uniform_Sample'][0] #dimension match
    
    Prior_Discrep_1 = msg[j]['discrp_p1_curr']
    Prior_Discrep_2 = msg[j]['discrp_p2_curr']

    # check correct number of dimensions of output
    assert (len(out['Uniform_Sample'])) == N or (len(out['Uniform_Sample'][0]) == N)
    # check size of ensemble
    assert len(Ensemble) == previous_ensamble_size +j+ 1 

    # test discrepancy values
    total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Ensemble, N)
    discrepency_value, discrep_p1, discrep_p2 = discrepancy_compute(Ensemble, N, Prior_Discrep_1, Prior_Discrep_2 )

    #This is useful when debuging but not actually testing functionality
    #marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Ensemble[:-1], N)
    #marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Ensemble, N, marg_total_discrep_p1, marg_total_discrep_p2)
    #assert marg_discrepency_value == total_discrepancy_value

    #Double check the discrp p1 and p2 didn't get messed up
    assert WithinEpsilon(discrepency_value ,total_discrepancy_value, eps * 10)

    assert WithinEpsilon(out['discrp_p1_curr'], discrep_p1, eps * 10)
    assert WithinEpsilon(out['discrp_p2_curr'], discrep_p2, eps * 10)
    assert WithinEpsilon(out['LSC'], discrepency_value, eps * 10)

    assert out['discr_ensmbl_p1'] == Prior_Discrep_1 + discrep_p1
    assert out['discr_ensmbl_p2'] == Prior_Discrep_2 + discrep_p2

    # check that components of discrepancy are passed through correctly
    assert out['discr_ensmbl_p1'] == Prior_Discrep_1 + out['discrp_p1_curr']
    assert out['discr_ensmbl_p2'] == Prior_Discrep_2 + out['discrp_p2_curr']
    print('Passed Case: ' + str(j) + '\n')






#Setup inputs
num_prior_particles =20
in_dict = {
    'New_sam_U': np.random.rand(num_prior_particles, N) ,
    'Discrep': 0,
    'discr_ensmbl_p1': 0,
    'discr_ensmbl_p2': 0,
    'N': N,
    'T': 30,
}
discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(in_dict['New_sam_U'], in_dict['N'])
in_dict['Discrep'] = discrepancy_value
in_dict['discr_ensmbl_p1'] = discrep_p1 
in_dict['discr_ensmbl_p2'] = discrep_p2 


init = in_dict.copy()  # in_dict is used later
fake_cores = 3
msg = [ { 'Uniform_Sample':  [],
    'discrp_p1_curr': [],
    'discrp_p2_curr': [],
    'T': 0 }
     for i in range(fake_cores)
     ]

Initialization_Output = simulatedAnnealing_initialization(init, 0)

#for i in range(fake_cores):
#    msg[i]['Uniform_Sample'] = (fake_cores) * [np.zeros_like(Initialization_Output['Uniform_Sample'])]

Running_Sample = []
for jj in range(fake_cores):
    Initialization_Output = simulatedAnnealing_initialization(init, jj)

    if jj==0:
        Discrep_Sample = init['New_sam_U']
    else:
        Discrep_Sample = np.vstack([init['New_sam_U'], Running_Sample] )

    discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(Discrep_Sample, in_dict['N'])
    #You need the running total of updated particles for the jth core
    if jj==0:
        Running_Sample =  Initialization_Output['Uniform_Sample']
    else:
        Running_Sample = np.vstack([Running_Sample, Initialization_Output['Uniform_Sample']] )
    
    msg[jj]['Uniform_Sample']   = Running_Sample
    msg[jj]['discrp_p1_curr']   = discrep_p1
    msg[jj]['discrp_p2_curr']   = discrep_p2
    msg[jj]['T']                = Initialization_Output['T']


#---------------------------------------
#Finished setting up
print('Finished setting up cluster of tests\n')
#---------------------------------------


previous_ensamble_size = len(in_dict['New_sam_U'])
for j in range(fake_cores):

    out = simulatedAnnealing_discrep(in_dict, j, msg[j])

    #After the jth core runs we will have j+1 many particles
    Ensemble = np.empty((j+1+previous_ensamble_size , N))

#3 sources of particles in the current ensamble
#1 Given by the in_ values
    Ensemble[:previous_ensamble_size ] = in_dict['New_sam_U'] 
#2 Given by the previous cores 
    for k in range(j):
        Ensemble[ k+previous_ensamble_size ] = msg[j]['Uniform_Sample'][k]
#3 the final core's single particle
    Ensemble[-1] = out['Uniform_Sample'][0] #dimension match
    
    Prior_Discrep_1 = msg[j]['discrp_p1_curr']
    Prior_Discrep_2 = msg[j]['discrp_p2_curr']

    # check correct number of dimensions of output
    assert (len(out['Uniform_Sample'])) == N or (len(out['Uniform_Sample'][0]) == N)
    # check size of ensemble
    assert len(Ensemble) == previous_ensamble_size +j+ 1 

    # test discrepancy values
    total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Ensemble, N)
    discrepency_value, discrep_p1, discrep_p2 = discrepancy_compute(Ensemble, N, Prior_Discrep_1, Prior_Discrep_2 )

    #This is useful when debuging but not actually testing functionality
    #marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Ensemble[:-1], N)
    #marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Ensemble, N, marg_total_discrep_p1, marg_total_discrep_p2)
    #assert marg_discrepency_value == total_discrepancy_value

    #Double check the discrp p1 and p2 didn't get messed up
    assert WithinEpsilon(discrepency_value ,total_discrepancy_value, eps * 10)

    assert WithinEpsilon(out['discrp_p1_curr'], discrep_p1, eps * 10)
    assert WithinEpsilon(out['discrp_p2_curr'], discrep_p2, eps * 10)
    assert WithinEpsilon(out['LSC'], discrepency_value, eps * 10)

    assert out['discr_ensmbl_p1'] == Prior_Discrep_1 + discrep_p1
    assert out['discr_ensmbl_p2'] == Prior_Discrep_2 + discrep_p2

    # check that components of discrepancy are passed through correctly
    assert out['discr_ensmbl_p1'] == Prior_Discrep_1 + out['discrp_p1_curr']
    assert out['discr_ensmbl_p2'] == Prior_Discrep_2 + out['discrp_p2_curr']
    print('Passed Case: ' + str(j+3) + '\n')




#Setup inputs
num_prior_particles =2000
in_dict = {
    'New_sam_U': np.random.rand(num_prior_particles, N) ,
    'Discrep': 0,
    'discr_ensmbl_p1': 0,
    'discr_ensmbl_p2': 0,
    'N': N,
    'T': 30,
}
discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(in_dict['New_sam_U'], in_dict['N'])
in_dict['Discrep'] = discrepancy_value
in_dict['discr_ensmbl_p1'] = discrep_p1 
in_dict['discr_ensmbl_p2'] = discrep_p2 


init = in_dict.copy()  # in_dict is used later
fake_cores = 3
msg = [ { 'Uniform_Sample':  [],
    'discrp_p1_curr': [],
    'discrp_p2_curr': [],
    'T': 0 }
     for i in range(fake_cores)
     ]

Initialization_Output = simulatedAnnealing_initialization(init, 0)

#for i in range(fake_cores):
#    msg[i]['Uniform_Sample'] = (fake_cores) * [np.zeros_like(Initialization_Output['Uniform_Sample'])]

Running_Sample = []
for jj in range(fake_cores):
    Initialization_Output = simulatedAnnealing_initialization(init, jj)

    if jj==0:
        Discrep_Sample = init['New_sam_U']
    else:
        Discrep_Sample = np.vstack([init['New_sam_U'], Running_Sample] )

    discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(Discrep_Sample, in_dict['N'])
    #You need the running total of updated particles for the jth core
    if jj==0:
        Running_Sample =  Initialization_Output['Uniform_Sample']
    else:
        Running_Sample = np.vstack([Running_Sample, Initialization_Output['Uniform_Sample']] )
    
    msg[jj]['Uniform_Sample']   = Running_Sample
    msg[jj]['discrp_p1_curr']   = discrep_p1
    msg[jj]['discrp_p2_curr']   = discrep_p2
    msg[jj]['T']                = Initialization_Output['T']


#---------------------------------------
#Finished setting up
print('Finished setting up cluster of tests\n')
#---------------------------------------


previous_ensamble_size = len(in_dict['New_sam_U'])
for j in range(fake_cores):

    out = simulatedAnnealing_discrep(in_dict, j, msg[j])

    #After the jth core runs we will have j+1 many particles
    Ensemble = np.empty((j+1+previous_ensamble_size , N))

#3 sources of particles in the current ensamble
#1 Given by the in_ values
    Ensemble[:previous_ensamble_size ] = in_dict['New_sam_U'] 
#2 Given by the previous cores 
    for k in range(j):
        Ensemble[ k+previous_ensamble_size ] = msg[j]['Uniform_Sample'][k]
#3 the final core's single particle
    Ensemble[-1] = out['Uniform_Sample'][0] #dimension match
    
    Prior_Discrep_1 = msg[j]['discrp_p1_curr']
    Prior_Discrep_2 = msg[j]['discrp_p2_curr']

    # check correct number of dimensions of output
    assert (len(out['Uniform_Sample'])) == N or (len(out['Uniform_Sample'][0]) == N)
    # check size of ensemble
    assert len(Ensemble) == previous_ensamble_size +j+ 1 

    # test discrepancy values
    total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Ensemble, N)
    discrepency_value, discrep_p1, discrep_p2 = discrepancy_compute(Ensemble, N, Prior_Discrep_1, Prior_Discrep_2 )

    #This is useful when debuging but not actually testing functionality
    #marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Ensemble[:-1], N)
    #marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Ensemble, N, marg_total_discrep_p1, marg_total_discrep_p2)
    #assert marg_discrepency_value == total_discrepancy_value

    #Double check the discrp p1 and p2 didn't get messed up
    assert WithinEpsilon(discrepency_value ,total_discrepancy_value, eps * 10)

    assert WithinEpsilon(out['discrp_p1_curr'], discrep_p1, eps * 10)
    assert WithinEpsilon(out['discrp_p2_curr'], discrep_p2, eps * 10)
    assert WithinEpsilon(out['LSC'], discrepency_value, eps * 10)

    assert out['discr_ensmbl_p1'] == Prior_Discrep_1 + discrep_p1
    assert out['discr_ensmbl_p2'] == Prior_Discrep_2 + discrep_p2

    # check that components of discrepancy are passed through correctly
    assert out['discr_ensmbl_p1'] == Prior_Discrep_1 + out['discrp_p1_curr']
    assert out['discr_ensmbl_p2'] == Prior_Discrep_2 + out['discrp_p2_curr']
    print('Passed Case: ' + str(j+6) + '\n')




#Setup inputs
num_prior_particles =2000
in_dict = {
    'New_sam_U': np.random.rand(num_prior_particles, N) ,
    'Discrep': 0,
    'discr_ensmbl_p1': 0,
    'discr_ensmbl_p2': 0,
    'N': N,
    'T': 30,
}
discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(in_dict['New_sam_U'], in_dict['N'])
in_dict['Discrep'] = discrepancy_value
in_dict['discr_ensmbl_p1'] = discrep_p1 
in_dict['discr_ensmbl_p2'] = discrep_p2 


init = in_dict.copy()  # in_dict is used later
fake_cores = 5
msg = [ { 'Uniform_Sample':  [],
    'discrp_p1_curr': [],
    'discrp_p2_curr': [],
    'T': 0 }
     for i in range(fake_cores)
     ]

Initialization_Output = simulatedAnnealing_initialization(init, 0)

#for i in range(fake_cores):
#    msg[i]['Uniform_Sample'] = (fake_cores) * [np.zeros_like(Initialization_Output['Uniform_Sample'])]

Running_Sample = []
for jj in range(fake_cores):
    Initialization_Output = simulatedAnnealing_initialization(init, jj)

    if jj==0:
        Discrep_Sample = init['New_sam_U']
    else:
        Discrep_Sample = np.vstack([init['New_sam_U'], Running_Sample] )

    discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(Discrep_Sample, in_dict['N'])
    #You need the running total of updated particles for the jth core
    if jj==0:
        Running_Sample =  Initialization_Output['Uniform_Sample']
    else:
        Running_Sample = np.vstack([Running_Sample, Initialization_Output['Uniform_Sample']] )
    
    msg[jj]['Uniform_Sample']   = Running_Sample
    msg[jj]['discrp_p1_curr']   = discrep_p1
    msg[jj]['discrp_p2_curr']   = discrep_p2
    msg[jj]['T']                = Initialization_Output['T']


#---------------------------------------
#Finished setting up
print('Finished setting up cluster of tests\n')
#---------------------------------------


previous_ensamble_size = len(in_dict['New_sam_U'])
for j in range(fake_cores):

    out = simulatedAnnealing_discrep(in_dict, j, msg[j])

    #After the jth core runs we will have j+1 many particles
    Ensemble = np.empty((j+1+previous_ensamble_size , N))

#3 sources of particles in the current ensamble
#1 Given by the in_ values
    Ensemble[:previous_ensamble_size ] = in_dict['New_sam_U'] 
#2 Given by the previous cores 
    for k in range(j):
        Ensemble[ k+previous_ensamble_size ] = msg[j]['Uniform_Sample'][k]
#3 the final core's single particle
    Ensemble[-1] = out['Uniform_Sample'][0] #dimension match
    
    Prior_Discrep_1 = msg[j]['discrp_p1_curr']
    Prior_Discrep_2 = msg[j]['discrp_p2_curr']

    # check correct number of dimensions of output
    assert (len(out['Uniform_Sample'])) == N or (len(out['Uniform_Sample'][0]) == N)
    # check size of ensemble
    assert len(Ensemble) == previous_ensamble_size +j+ 1 

    # test discrepancy values
    total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Ensemble, N)
    discrepency_value, discrep_p1, discrep_p2 = discrepancy_compute(Ensemble, N, Prior_Discrep_1, Prior_Discrep_2 )

    #This is useful when debuging but not actually testing functionality
    #marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Ensemble[:-1], N)
    #marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Ensemble, N, marg_total_discrep_p1, marg_total_discrep_p2)
    #assert marg_discrepency_value == total_discrepancy_value

    #Double check the discrp p1 and p2 didn't get messed up
    assert WithinEpsilon(discrepency_value ,total_discrepancy_value, eps * 10)

    assert WithinEpsilon(out['discrp_p1_curr'], discrep_p1, eps * 10)
    assert WithinEpsilon(out['discrp_p2_curr'], discrep_p2, eps * 10)
    assert WithinEpsilon(out['LSC'], discrepency_value, eps * 10)

    assert out['discr_ensmbl_p1'] == Prior_Discrep_1 + discrep_p1
    assert out['discr_ensmbl_p2'] == Prior_Discrep_2 + discrep_p2

    # check that components of discrepancy are passed through correctly
    assert out['discr_ensmbl_p1'] == Prior_Discrep_1 + out['discrp_p1_curr']
    assert out['discr_ensmbl_p2'] == Prior_Discrep_2 + out['discrp_p2_curr']
    print('Passed Case: ' + str(j+9) + '\n')




#Setup inputs
num_prior_particles =2000
in_dict = {
    'New_sam_U': np.random.rand(num_prior_particles, N) ,
    'Discrep': 0,
    'discr_ensmbl_p1': 0,
    'discr_ensmbl_p2': 0,
    'N': N,
    'T': 30,
}
discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(in_dict['New_sam_U'], in_dict['N'])
in_dict['Discrep'] = discrepancy_value
in_dict['discr_ensmbl_p1'] = discrep_p1 
in_dict['discr_ensmbl_p2'] = discrep_p2 


init = in_dict.copy()  # in_dict is used later
fake_cores = 50
msg = [ { 'Uniform_Sample':  [],
    'discrp_p1_curr': [],
    'discrp_p2_curr': [],
    'T': 0 }
     for i in range(fake_cores)
     ]

Initialization_Output = simulatedAnnealing_initialization(init, 0)

#for i in range(fake_cores):
#    msg[i]['Uniform_Sample'] = (fake_cores) * [np.zeros_like(Initialization_Output['Uniform_Sample'])]

Running_Sample = []
for jj in range(fake_cores):
    Initialization_Output = simulatedAnnealing_initialization(init, jj)

    if jj==0:
        Discrep_Sample = init['New_sam_U']
    else:
        Discrep_Sample = np.vstack([init['New_sam_U'], Running_Sample] )

    discrepancy_value, discrep_p1, discrep_p2 = total_discrepancy_compute(Discrep_Sample, in_dict['N'])
    #You need the running total of updated particles for the jth core
    if jj==0:
        Running_Sample =  Initialization_Output['Uniform_Sample']
    else:
        Running_Sample = np.vstack([Running_Sample, Initialization_Output['Uniform_Sample']] )
    
    msg[jj]['Uniform_Sample']   = Running_Sample
    msg[jj]['discrp_p1_curr']   = discrep_p1
    msg[jj]['discrp_p2_curr']   = discrep_p2
    msg[jj]['T']                = Initialization_Output['T']


#---------------------------------------
#Finished setting up
print('Finished setting up cluster of tests\n')
#---------------------------------------


previous_ensamble_size = len(in_dict['New_sam_U'])
for j in range(fake_cores):

    out = simulatedAnnealing_discrep(in_dict, j, msg[j])

    #After the jth core runs we will have j+1 many particles
    Ensemble = np.empty((j+1+previous_ensamble_size , N))

#3 sources of particles in the current ensamble
#1 Given by the in_ values
    Ensemble[:previous_ensamble_size ] = in_dict['New_sam_U'] 
#2 Given by the previous cores 
    for k in range(j):
        Ensemble[ k+previous_ensamble_size ] = msg[j]['Uniform_Sample'][k]
#3 the final core's single particle
    Ensemble[-1] = out['Uniform_Sample'][0] #dimension match
    
    Prior_Discrep_1 = msg[j]['discrp_p1_curr']
    Prior_Discrep_2 = msg[j]['discrp_p2_curr']

    # check correct number of dimensions of output
    assert (len(out['Uniform_Sample'])) == N or (len(out['Uniform_Sample'][0]) == N)
    # check size of ensemble
    assert len(Ensemble) == previous_ensamble_size +j+ 1 

    # test discrepancy values
    total_discrepancy_value, total_discrep_p1, total_discrep_p2 = total_discrepancy_compute(Ensemble, N)
    discrepency_value, discrep_p1, discrep_p2 = discrepancy_compute(Ensemble, N, Prior_Discrep_1, Prior_Discrep_2 )

    #This is useful when debuging but not actually testing functionality
    #marg_total_discrepancy_value, marg_total_discrep_p1, marg_total_discrep_p2 = total_discrepancy_compute(Ensemble[:-1], N)
    #marg_discrepency_value, marg_discrep_p1, marg_discrep_p2 = discrepancy_compute(Ensemble, N, marg_total_discrep_p1, marg_total_discrep_p2)
    #assert marg_discrepency_value == total_discrepancy_value

    #Double check the discrp p1 and p2 didn't get messed up
    assert WithinEpsilon(discrepency_value ,total_discrepancy_value, eps * 10)

    assert WithinEpsilon(out['discrp_p1_curr'], discrep_p1, eps * 10)
    assert WithinEpsilon(out['discrp_p2_curr'], discrep_p2, eps * 10)
    assert WithinEpsilon(out['LSC'], discrepency_value, eps * 10)

    assert out['discr_ensmbl_p1'] == Prior_Discrep_1 + discrep_p1
    assert out['discr_ensmbl_p2'] == Prior_Discrep_2 + discrep_p2

    # check that components of discrepancy are passed through correctly
    assert out['discr_ensmbl_p1'] == Prior_Discrep_1 + out['discrp_p1_curr']
    assert out['discr_ensmbl_p2'] == Prior_Discrep_2 + out['discrp_p2_curr']
    print('Passed Case: ' + str(j+14) + '\n')

print('Finished simulatedAnnealing_discrp tests')
