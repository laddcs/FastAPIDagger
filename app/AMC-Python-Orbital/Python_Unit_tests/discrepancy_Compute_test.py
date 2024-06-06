import numpy as np
from Python_Translation.simAnneal.discrepancy_Compute import discrepancy_compute
# no previous discrepancy
N = 6
num_ensamble = 1
U_0 = np.ones((num_ensamble, N)) * 0.5
Prev_Discrp_pt1 = 0
Prev_Discrp_pt2 = 0

Discrp, Discrp_pt1, Discrp_pt2 = discrepancy_compute(U_0, N, Prev_Discrp_pt1, Prev_Discrp_pt2)

assert Discrp_pt1 == 1
assert Discrp_pt2 == 1
assert np.isclose(Discrp, ((13/12)**N) - (2/num_ensamble)*Discrp_pt1 + (1/num_ensamble**2)*Discrp_pt2)
print("pass test1")

#no previous discrepency, but previous values
N = 6
num_ensamble  = 100
U_0 = 0.5 * np.ones((num_ensamble, N))
Prev_Discrp_pt1 = 0
Prev_Discrp_pt2 = 0

Discrp, Discrp_pt1, Discrp_pt2 = discrepancy_compute(U_0, N, Prev_Discrp_pt1, Prev_Discrp_pt2)

assert Discrp_pt1 == 1
assert Discrp_pt2 == 199
assert Discrp ==  (13/12)**N  - 2/num_ensamble *Discrp_pt1  + 1/num_ensamble**2 *Discrp_pt2
print("pass test2")
#previous discrepency, previous values
N = 6
num_ensamble  = 100
U_0 = 0.5 * np.ones((num_ensamble, N))
Prev_Discrp_pt1 = 10
Prev_Discrp_pt2 = 10

Discrp, Discrp_pt1, Discrp_pt2 = discrepancy_compute(U_0, N, Prev_Discrp_pt1, Prev_Discrp_pt2)

assert Discrp_pt1 == 1
assert Discrp_pt2 == 199
#TODO ask if thiss is the best way to code this:
#assert Discrp_pt1 == 1 + Prev_Discrp_pt1
#assert Discrp_pt2 == 199 + Prev_Discrp_pt2
assert Discrp ==  (13/12)**N  - 2/num_ensamble *(Discrp_pt1 + Prev_Discrp_pt1)   + 1/num_ensamble**2 *(Discrp_pt2+ Prev_Discrp_pt2)
print("pass test3")
#previous discrepency, previous values
N = 6
num_ensamble  = 100
U_0 = 0.5 * np.ones((num_ensamble, N))
Prev_Discrp_pt1 = 100
Prev_Discrp_pt2 = 50

Discrp, Discrp_pt1, Discrp_pt2 = discrepancy_compute(U_0, N, Prev_Discrp_pt1, Prev_Discrp_pt2)

assert Discrp_pt1 == 1
assert Discrp_pt2 == 199
assert abs( -Discrp + (13/12)**N  - 2/num_ensamble *(Discrp_pt1 + Prev_Discrp_pt1)   + 1/num_ensamble**2 *(Discrp_pt2+ Prev_Discrp_pt2) ) < np.finfo(float).eps *10
print("pass test4")
print('Finished discrepency_compute')
