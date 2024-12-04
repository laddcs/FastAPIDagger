from Python_Translation_orbital.simAnneal.discrepancy_Compute import discrepancy_compute
def total_discrepancy_compute(Sample_Particles, *args):
    if len(args) > 0:
        N = args[0]
    else:
        N = len(Sample_Particles[0])
    num_particles = len(Sample_Particles)
    Prev_Discrp_pt1 = 0
    Prev_Discrp_pt2 = 0

    for i in range(1, num_particles+1):
        Sub_Sample = Sample_Particles[:i][:]

        Discrp, Discrp_pt1, Discrp_pt2 = discrepancy_compute(Sub_Sample, N, Prev_Discrp_pt1, Prev_Discrp_pt2)
        Prev_Discrp_pt1 += Discrp_pt1
        Prev_Discrp_pt2 += Discrp_pt2
    Discrp_pt1 = Prev_Discrp_pt1
    Discrp_pt2 = Prev_Discrp_pt2
    return Discrp, Discrp_pt1, Discrp_pt2