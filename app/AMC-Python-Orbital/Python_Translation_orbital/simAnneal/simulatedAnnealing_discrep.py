
import numpy as np
#from numpy import zeros, eye, matlib
from scipy.linalg import cholesky
from Python_Translation_orbital.simAnneal.discrepancy_Compute import discrepancy_compute
from Python_Translation_orbital.simAnneal.inbox import inbox

def simulatedAnnealing_discrep(in_, core_index, passed_data):

    #I think this initial setting can be skipped and just set with 
    # input variables
    N = in_['N']
    #Use input T since not cooling
    T = in_['T']
    # needs to be updated similar to initialization
    # th_curr will only exist for core_index > 1 and only contain at most the # added in the current particle addition loop

    #The very last particle in the message is our starting value here
    th0 = passed_data['Uniform_Sample'][-1]  # assign the value of passed_sam


#Our passed ensamble logic
    U0_parent = in_['New_Sam_U']
    if len(passed_data['Uniform_Sample']) >1:
        if core_index ==0:
            print("Should never have candidate with index")
        #Add everything but the last candidate particle to the exisiting ensamble
        U0 = np.vstack( [U0_parent, passed_data['Uniform_Sample'][:-1] ] )

        Prior_discrep_value_1 = passed_data['discrp_p1_curr'] 
        Prior_discrep_value_2 = passed_data['discrp_p2_curr'] 
    else:
        U0 = U0_parent
        Prior_discrep_value_1 = in_['discr_ensmbl_p1'] 
        Prior_discrep_value_2 = in_['discr_ensmbl_p2'] 

    # current best estimate for the nth ensemble, using the new message
    # instead of 'in' because 'in' references the starting point before parallel computing

    # discrp_p1 & discrp_p2 for the current core are also passed but are not helpful without the
    # value of the cost function since I'm looking at the current ensemble

    # reinitialize certain variables depending on parent/child designation

    U0_upd = U0

    # data generation for discrepancy computation

    Dom = np.repeat([[0, 1]], N, axis=0)  # discrepancy uniform ensemble [0,1]
    num_steps_in_single_temp = 200  # MCMC per T

    # AVF mods (optimized)
    const = 1e-1  # original
    psig = const * np.eye(N)
    R_SA = np.linalg.cholesky(psig)
    R_SA_ind = R_SA[0, 0]

    nevals = 10
    Dtest = np.zeros((nevals, 1))
    for i in range(nevals):
        cand = np.random.rand(1, N)
        U0_upd_cand = np.vstack((U0, cand))
        a, b, c = discrepancy_compute(U0_upd_cand, N, Prior_discrep_value_1, Prior_discrep_value_2)
        # print(a,b,c)
        Dtest[i] = a

    Dtest_sorted = np.sort(Dtest)
    # print(Dtest_sorted[-1] , Dtest_sorted[0] )
    k = 10 ** np.floor(np.log10(max((Dtest_sorted[-1] - Dtest_sorted[0]), 0.000001)))

    #k = 1

    # -------------------------------------------------------------------
    # dummy k initialization
    # k = 1  # The parameter in the MH acceptance criteria

    # not the cleanest, but L_curr needs to be recomputed based on the
    # current initial sample (from SA initialization)

#Just using th0 as our initial guess from the new_ens
#Should handle all of this

    U0_upd_th0 = np.vstack([U0_upd, th0] )

    #print('Initial discrep values:')
    #print([discr_ensmbl_p1, discr_ensmbl_p2] )
    L_curr, discrp_p1, discrp_p2 = discrepancy_compute(U0_upd_th0, N, Prior_discrep_value_1, Prior_discrep_value_2   )
    #print([L_curr, discrp_p1, discrp_p2 ] )


    LSC = L_curr  # estimate minimun global cost
    DSC_p1 = discrp_p1
    DSC_p2 = discrp_p2
    discrp_p1_curr = discrp_p1
    discrp_p2_curr = discrp_p2

    th_curr = th0 #[0] #dimension fix cludge here
    evalnum = 1
    THSC = th_curr  # current estimate global minimum
    # technically, the new_ens is not 'new' data

    thcyl = np.zeros((num_steps_in_single_temp, N))  # To store every accepted sample
    i = 1

    while i <= num_steps_in_single_temp:
        th_prop = [0] * N
        for q in range(N):
            th_prop[q] = th_curr[q] + np.random.randn() * R_SA_ind

            #Truncate the normal distribution here to always give values
            #between 0 and 1
            while (th_prop[q] < 0).any() or (th_prop[q] > 1).any():
                th_prop[q] = th_curr[q] + np.random.randn() * R_SA_ind

        if inbox(Dom, th_prop):
            L_prop, discrp_p1, discrp_p2 = discrepancy_compute(np.vstack([U0_upd,th_prop]), N, discrp_p1_curr, discrp_p2_curr )
            if L_prop < LSC:
                LSC = L_prop
                THSC = th_prop
                DSC_p1 = discrp_p1
                DSC_p2 = discrp_p2
                #discrp_p1_curr = discrp_p1
                #discrp_p2_curr = discrp_p2
            delta = L_prop - L_curr
            if delta < 0:
                th_curr = th_prop
                L_curr = L_prop
                discrp_p1_curr = discrp_p1
                discrp_p2_curr = discrp_p2
            elif T != 0: #Acceptance probablity is 0 if T = 0
                accept_prob = np.exp(-delta/(k*T));
                #accept_prob = np.exp(-k/T)
                u = np.random.random_sample() #uniform random sample in [0,1)

                if u < accept_prob:
                    th_curr = th_prop
                    L_curr = L_prop
                    discrp_p1_curr = discrp_p1
                    discrp_p2_curr = discrp_p2
            thcyl[i - 1] = th_curr
            i += 1
            evalnum += 1


    #print([L_curr, discrp_p1, discrp_p2 ] )
    out = {}
    out['L_curr'] = L_curr
        # pass the global optimal, not the landing point
    #Want to rename and standardize these two below with initialization file
    #out['discr_ensmbl_p1'] = DSC_p1
    #out['discr_ensmbl_p2'] = DSC_p2
    # need the individual contribution of each particle to add to the global running sum
    out['discrp_p1_curr'] = DSC_p1
    out['discrp_p2_curr'] = DSC_p2

    out['Uniform_Sample'] = [THSC]
    out['discr_ensmbl_p1'] = Prior_discrep_value_1 + DSC_p1
    out['discr_ensmbl_p2'] = Prior_discrep_value_2 + DSC_p2
    # need the individual contribution of each particle to add to the global running sum
    out['T'] = T #Verify not changed
 #   out['Discrep'] = (13 / 12) ** N - 2 / (out['NSAM']) * (out['discr_ensmbl_p1']) + 1 / ((out['NSAM']) ** 2) * (out['discr_ensmbl_p2'])
    out['LSC'] = LSC 




    return out