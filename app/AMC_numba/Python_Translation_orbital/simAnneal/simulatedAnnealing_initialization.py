import sys
sys.path.insert(1, r'C:\Users\nheml\Repos\AMC')

from Python_Translation_orbital.simAnneal.discrepancy_Compute import discrepancy_compute
import numpy as np
from Python_Translation_orbital.simAnneal.inbox import inbox


def simulatedAnnealing_initialization(inp, idx):
    """
    Structure of the inputs:
    inp.U0: current uniform ensemble
    inp.discr_ensmbl_p1: current value discrepancy formula, part 1
    inp.discr_ensmbl_p2: current value discrepancy formula, part 2
    inp.N: dimension of the system
    Structure of the outputs:
    out.Uniform_Sample: uniform samples in N dimensions
    out.Discrep : discrepancy values corresponding to the optimal samples
    out.discr_ensmbl_p1_out: updated value discrepancy formula, part 1
    out.discr_ensmbl_p2_out: updated value discrepancy formula, part 2
    """
    U0_parent = []
    U0_parent = inp['New_Sam_U']

 #   if idx == 0:
 #       U0_parent = inp['New_sam_U']
 #   else:
 #       U0_parent = np.vstack( [U0_parent, [inp['New_sam_U']] ] )

    N = inp['N']
    U0 = U0_parent
    NSAM = len(U0)

    Tmax = 35

    Dom = np.array([[0, 1] for i in range(N)])
    CYL = 200
    const = 1e-1
    psig = const * np.eye(N)
    R_SA = np.linalg.cholesky(psig)

    R_SA_ind = R_SA[0, 0]
    relaxp = 0.3
    Tmin = 0.02

    Prior_discrep_value_1 = inp['discr_ensmbl_p1']
    Prior_discrep_value_2 = inp['discr_ensmbl_p2']
    nevals = 10
    Dtest = np.zeros((nevals,1))
    for i in range(nevals):
        cand = np.random.rand(1, N)
        U0_upd_cand = np.vstack((U0, cand))
        a,b,c = discrepancy_compute(U0_upd_cand, N, Prior_discrep_value_1, Prior_discrep_value_2)
        #print(a,b,c)
        Dtest[i] = a

    Dtest_sorted = np.sort(Dtest)
    #print(Dtest_sorted[-1] , Dtest_sorted[0] )
    k = 10 ** np.floor(np.log10(max((Dtest_sorted[-1] - Dtest_sorted[0]),0.000001)))


    #k = 1
    th0 = [0.5] * N

    if len(U0) != 0:
        U0_th0 = np.vstack([U0, [th0]])
    else:
        U0_th0 = [th0]

    L_curr, discrp_p1, discrp_p2 = discrepancy_compute(U0_th0, N, inp['discr_ensmbl_p1'],
                                                       inp['discr_ensmbl_p2'])

    th_curr = th0
    evalnum = 1
    LSC = L_curr
    THSC = th_curr
    DSCRP_p1 = discrp_p1
    DSCRP_p2 = discrp_p2
    discrp_p1_curr = discrp_p1
    discrp_p2_curr = discrp_p2
    T = Tmax
    #TODO: think more about how to initialize this and if this data type is good
    thcyl = [[0 for x in range(N)] for y in range(CYL) ]
    i = 1
    while i <= CYL:
        # sample from a multivariance gaussian centered at the current location

        # invoking independence assumption based on proposal density
        th_prop = [0] * N

        for q in range(N):
            th_prop[q] = th_curr[q] + np.random.normal() * R_SA_ind

            while (th_prop[q] < 0) or (th_prop[q] > 1):
                th_prop[q] = th_curr[q] + np.random.normal() * R_SA_ind
        # determine whether or not the associated candidate is within the
        # domain of interest

        if len(U0) != 0:
            U0_th_prop = np.vstack([U0, [th_prop]])
        else:
            U0_th_prop = [th_prop]

#   1.5331e-04
        if inbox(Dom, th_prop):
            # filename = "data.txt"
            # with open(filename, "r") as file:
            #     data_list = [list(map(float, line.split())) for line in file.readlines()]
            # array = np.array(data_list)
            # U0_th_prop = array

            L_prop, discrp_p1, discrp_p2 = discrepancy_compute(U0_th_prop, N, inp['discr_ensmbl_p1'], inp['discr_ensmbl_p2'])
            # store data for analysis
            # print(U0_th_prop)
            # print(L_prop)
            if L_prop < LSC:
                LSC = L_prop
                THSC = th_prop
                DSCRP_p1 = discrp_p1
                DSCRP_p2 = discrp_p2
            delta = L_prop - L_curr  # compute the change in cost
            # if there a a cost reduction, accept the candidate
            if delta < 0:  # cost reduction

                th_curr = th_prop
                L_curr = L_prop
                discrp_p1_curr = discrp_p1
                discrp_p2_curr = discrp_p2
            else:  # cost increase
                # if there is a cost increse, determine the acceptance probability
                if T == 0:
                    break
                accept_prob = np.exp(-k / T)
                accept_prob = np.exp(-delta/(k*T))
                u = np.random.uniform()
                if u < accept_prob:
                    th_curr = th_prop
                    L_curr = L_prop
                    discrp_p1_curr = discrp_p1
                    discrp_p2_curr = discrp_p2

            thcyl[i] = th_curr  # The states accepted including increase
            i += 1  # increment the iteration counter
            evalnum += 1
        # cool the temperature based on the relaxation parameter
        if T > 0.5:  # Cooling
            T = T * relaxp
        elif T < Tmin:
            T = 0
        elif T > 0:
            T = max(T - 0.05, 0)
    out = {}
    # output the initalization cycle data
    # pass the global optimal as opposed to the landing location
    out['Uniform_Sample'] = [THSC]
    out['discr_ensmbl_p1'] = inp['discr_ensmbl_p1'] + DSCRP_p1
    out['discr_ensmbl_p2'] = inp['discr_ensmbl_p2'] + DSCRP_p2
    # need the individual contribution of each particle to add to the global running sum
    out['discrp_p1_curr'] = DSCRP_p1
    out['discrp_p2_curr'] = DSCRP_p2
    out['T'] = T
    out['NSAM'] = NSAM + 1
    out['Discrep'] = (13 / 12) ** N - 2 / (out['NSAM']) * (out['discr_ensmbl_p1']) + 1 / ((out['NSAM']) ** 2) * (out['discr_ensmbl_p2'])
    out['Discrep1'] = (13 / 12) ** N - 2 / (out['NSAM']) * (out['discrp_p1_curr']) + 1 / ((out['NSAM']) ** 2) * (out['discrp_p2_curr'])
    out['LSC'] = LSC 

    return out