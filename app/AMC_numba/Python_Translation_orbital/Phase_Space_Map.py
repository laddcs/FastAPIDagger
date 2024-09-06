import numpy as np
from scipy.stats import norm, chi2,f, levy_stable

def Phase_Space_Map(Particles, Distribution_Type, Distribution_Parameters):
    # Get the number of distribution parameters
    Num_Distribution_Parameters = len(Distribution_Parameters)

    # Select the corresponding distribution object from scipy.stats based on the input Distribution_Type
    if Distribution_Type == 'Normal':
        dist = norm
    elif Distribution_Type == 'Chisquare':
        dist = chi2
    elif Distribution_Type == 'Noncentral F':
        dist = f
    elif Distribution_Type == 'Stable':
        dist = levy_stable
    else:
        raise ValueError(f"Invalid distribution type: {Distribution_Type}")

    # Map the particles to phase space using the inverse CDF function
    if Num_Distribution_Parameters == 0:
        # If there are no parameters, just return the particles
        Phase_Space_Particles = Particles
    elif Num_Distribution_Parameters == 1:
        Phase_Space_Particles = dist.ppf(Particles, Distribution_Parameters[0])
    elif Num_Distribution_Parameters == 2:
        Phase_Space_Particles = dist.ppf(Particles, Distribution_Parameters[0], Distribution_Parameters[1])
    elif Num_Distribution_Parameters == 3:
        Phase_Space_Particles = dist.ppf(Particles, Distribution_Parameters[0], Distribution_Parameters[1], Distribution_Parameters[2])
    elif Num_Distribution_Parameters == 4:
        Phase_Space_Particles = dist.ppf(Particles, Distribution_Parameters[0], Distribution_Parameters[1], Distribution_Parameters[2], Distribution_Parameters[3])

    return Phase_Space_Particles
