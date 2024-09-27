import numpy as np

def discrepancy_compute(U_O, N, Prev_Discrp_pt1, Prev_Discrp_pt2):
    #TODO: Check that this works with 1 particle in U_0
    U_O = np.array(U_O) #Convert to numpy array if not already of type
    candidate = U_O[-1][:]
    # Centered L2-Discrepancy
    v = np.abs(candidate - 0.5 )

    P1_r = 1 + (v - v * v) * 0.5

    Discrp_pt1 = np.prod(P1_r, axis=0)

    P2_r = np.prod(1 + 0.5 * (np.abs(U_O - 0.5) + v - np.abs(U_O - candidate)), axis=1)
    Discrp_pt2 = 2 * np.sum(P2_r) - P2_r[-1]
    num_samples = U_O.shape[0]
    Discrp = (13 / 12) ** N + (
                (-2) * (Discrp_pt1 + Prev_Discrp_pt1) + (Discrp_pt2 + Prev_Discrp_pt2) / num_samples) / num_samples
    return Discrp, Discrp_pt1, Discrp_pt2