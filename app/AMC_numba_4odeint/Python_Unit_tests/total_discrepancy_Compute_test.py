import sys
sys.path.insert(1, r'C:\Users\nheml\Repos\AMC')

import numpy as np
from Python_Translation.simAnneal.total_discrepancy_Compute import total_discrepancy_compute
from Python_Translation.simAnneal.discrepancy_Compute import discrepancy_compute
#no previous discrepancy, single candidate
N = 6
num_ensamble  = 1
U_0 = 0.5 * np.ones((num_ensamble, N))

t_Discrp, t_Discrp_pt1, t_Discrp_pt2 = total_discrepancy_compute(U_0, N)

assert(t_Discrp_pt1 == 1)
assert(t_Discrp_pt2 == 1)
assert(t_Discrp ==  (13/12)**N  - 2/num_ensamble *t_Discrp_pt1  + 1/num_ensamble**2 *t_Discrp_pt2)



#2 particles
N = 6

#explicitly compute partial discrepancy version
Prev_Discrp_pt1 = 0
Prev_Discrp_pt2 = 0
Discrp_1, partial_Discrp_pt1_1, partial_Discrp_pt2_1 = discrepancy_compute(U_0, N, Prev_Discrp_pt1, Prev_Discrp_pt2)
assert(t_Discrp == Discrp_1)

num_ensamble  = 2
U_0 = 0.5 * np.ones((num_ensamble, N))
partial_Discrp, partial_Discrp_pt1_2, partial_Discrp_pt2_2 = discrepancy_compute(U_0, N, partial_Discrp_pt1_1, partial_Discrp_pt2_1)

#compute total discrepancy
Discrp, Discrp_pt1, Discrp_pt2 = total_discrepancy_compute(U_0, N)
explicit_calc =  (13/12)**N  - 2/num_ensamble *Discrp_pt1  + 1/num_ensamble**2 *Discrp_pt2
assert( Discrp == explicit_calc)

assert( Discrp_pt1 == partial_Discrp_pt1_1 + partial_Discrp_pt1_2)
assert( Discrp_pt2 == partial_Discrp_pt2_1 + partial_Discrp_pt2_2)
assert( Discrp ==  partial_Discrp)





#3 particles
N = 6

num_ensamble  = 3
U_0 = 0.5 * np.ones((num_ensamble, N))
partial_Discrp, partial_Discrp_pt1_3, partial_Discrp_pt2_3 = discrepancy_compute(U_0, N, partial_Discrp_pt1_1 +partial_Discrp_pt1_2, partial_Discrp_pt2_1 +partial_Discrp_pt2_2)

#compute total discrepancy
Discrp, Discrp_pt1, Discrp_pt2 = total_discrepancy_compute(U_0, N)
explicit_calc =  (13/12)**N  - 2/num_ensamble *Discrp_pt1  + 1/num_ensamble**2 *Discrp_pt2
assert Discrp == explicit_calc

assert Discrp_pt1 == partial_Discrp_pt1_1 + partial_Discrp_pt1_2 + partial_Discrp_pt1_3
assert Discrp_pt2 == partial_Discrp_pt2_1 + partial_Discrp_pt2_2 + partial_Discrp_pt2_3
assert Discrp ==  partial_Discrp
print("Pass")