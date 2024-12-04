
import sys
sys.path.insert(1, r'C:\Users\nheml\Repos\AMC')
from Python_Translation.simAnneal.simulatedAnnealing_initialization import simulatedAnnealing_initialization
from Python_Translation.simAnneal.simulatedAnnealing_discrep_Multi_Thread import simulatedAnnealing_discrep_Multi_Thread
from Python_Translation.simAnneal.discrepancy_Compute import discrepancy_compute
from Python_Translation.simAnneal.total_discrepancy_Compute import total_discrepancy_compute
import numpy as np
import threading



def spmd_simulatedAnnealing(in_dict, discr_ensmbl_p1, discr_ensmbl_p2, N, cores):

#Format of the init dicitionary
#THis should be setup by the driver/particle addition before getting called
#    in_dict= {
#     'New_sam_U': [[0.6,0.6,0.6,0.6,0.6,0.6],[0.7,0.7,0.7,0.6,0.6,0.6]],
#     'discr_ensmbl_p1': 0,
#     'discr_ensmbl_p2': 0,
#     'N': N,
#     'Discrep': 0,
#     }



################################################################
#SETUP INPUTS FOR sim anneal discrep
################################################################

#Force input discrepency to be passed values
    in_dict['discr_ensmbl_p1'] = discr_ensmbl_p1
    in_dict['discr_ensmbl_p2'] = discr_ensmbl_p2
    in_dict['N'] = N

    msg = [ { 'Uniform_Sample':  [],
        'discrp_p1_curr': [],
        'discrp_p2_curr': [],
        'T': 0 }
         for i in range(cores)
         ]


    Running_Sample = []
    for jj in range(cores):
        Initialization_Output = simulatedAnnealing_initialization(in_dict, jj)

        if jj==0:
            Discrep_Sample = in_dict['New_sam_U']
        else:
            Discrep_Sample = np.vstack([in_dict['New_sam_U'], Running_Sample] )

#Should switch this to dsicrep compute to increase speed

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

################################################################
#End input setup
################################################################





    #Setup blank new sample
    Outputs = [0]*cores
################################################################
    #Start temperature cycle
################################################################
    Tmax = in_dict['T'] 
    T = Tmax
    annealT  = Tmax
    Tmin = 0.02
    relaxp = 0.3  # Cooling parameter
    while annealT > Tmin:

    ################################################################
        #Begin Multithreading portion
    ################################################################

        Outputs = [0]*cores
        input_list = [(in_dict, j, msg[j], Outputs) for j in range(cores)]

        threads = []
        for input_value in input_list:
            thread = threading.Thread(target=simulatedAnnealing_discrep_Multi_Thread, args=(input_value[0], input_value[1], input_value[2], input_value[3]))
            #thread = threading.Thread(target=print, args=('Stuff'))
            threads.append(thread)
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()

    ################################################################
        #End Multithreading portion
    ################################################################

        annealT = T
    # cool the temperature based on the relaxation parameter
        if T > 0.5:  # Cooling
            T = T * relaxp
        elif T <= Tmin:
            T = 0
        elif T > 0:
            T = max(T - 0.05, 0)



        #Only setup messages if we are going to do another cycle
        if annealT > Tmin:
            Running_Sample =  [Outputs[0]['Uniform_Sample'][0]]

            #Update the messages for next cycle
            in_dict['T'] = T

            msg[0]['Uniform_Sample'] = Running_Sample
            msg[0]['T'] = T #thread zero only gets updated temperature
            msg[0]['discrp_p1_curr'] = Outputs[0]['discr_ensmbl_p1']
            msg[0]['discrp_p2_curr'] = Outputs[0]['discr_ensmbl_p2']
            msg[0]['LSC'] = Outputs[0]['LSC']

            for j in range( cores - 1 ): #every core needs to update next in line but the last one

                Running_Sample = np.vstack([Running_Sample, Outputs[j+1]['Uniform_Sample'][0]] )
                #Using current data we update the next cores message
                msg[j+1]['Uniform_Sample'] = Running_Sample
                msg[j+1]['discrp_p1_curr'] = Outputs[j]['discr_ensmbl_p1']
                msg[j+1]['discrp_p2_curr'] = Outputs[j]['discr_ensmbl_p2']
                msg[j+1]['T'] = T
                msg[j+1]['LSC'] = Outputs[j]['LSC']



################################################################
    #end temperature cycle
################################################################

    Running_Sample = in_dict['New_sam_U']
    Discrep_p1 = in_dict['discr_ensmbl_p1']  
    Discrep_p2 = in_dict['discr_ensmbl_p2']  
    New_Sam_U = np.zeros((cores, N) )

    for j in range( cores): 
        #take most up to date particle position from each core
        New_Sam_U[j] = Outputs[j]['Uniform_Sample'][0]

        #Recompute discrepency with optimal particle possitions:
        Running_Sample= np.vstack([Running_Sample, New_Sam_U[j]] )
        discrepancy_value, discrep_p1, discrep_p2 = discrepancy_compute(Running_Sample, in_dict['N'], Discrep_p1, Discrep_p2)
        Discrep_p1 += discrep_p1
        Discrep_p2 += discrep_p2 



    #start with all the particles in_dict and then add cores many
    #num_particles = len(in_dict['New_sam_U']) + cores
    #Discrep_pts = (13 / 12) ** N - 2 / (num_particles) * (msg[-1]['discrp_p1_curr']) + 1 / ((num_particles) ** 2) * (msg[-1]['discrp_p2_curr'])
#    Discrep_pts = Outputs[-1]['LSC']
#    Discrep_p1 =  Outputs[-1]['discr_ensmbl_p1']
#    Discrep_p2 =  Outputs[-1]['discr_ensmbl_p2']

    Discrep_pts = discrepancy_value
    return New_Sam_U, Discrep_p1, Discrep_p2, Discrep_pts
