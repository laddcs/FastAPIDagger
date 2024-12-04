import numpy as np
from scipy.integrate import odeint

def Alt_Prop_Func(Propagator_Inputs, Particles):
    for index in range(Particles.shape[0]):
        def Harmonic_Equation_Object(t, x):
            # Define the harmonic equation here
            return [x[1], -x[0]]


        # Particle_series = odeint(Harmonic_Equation_Object, Particles[index, :],
        #                          [Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']],
        #                          rtol=1e-9, atol=1e-10)[-1,
        #                   :]  # odeint outputs a whole new time series, only need the 'final' positon of the particle at Final_Time

        # Add in the random noise component
        # White_Noise = Propagator_Inputs['White_Noise'][index, -1]
        # Scalar = Propagator_Inputs['Noise_Ensamble'][index]

        # Scale the noise component by the drawn parameter
        # Propagated_Particles[index, :] = [Particle_series[0] + Scalar * White_Noise, Particle_series[1]]

    time_series = []
    Particle_series = []
    if Propagator_Inputs['Track_First_Particle']:
        # Technically I am recalculating the same stuff as above
        # with the 1st particle but there should be no difference
        # between running this singularly and running
        # this as the first element of the parallel for loop
        # Particle_series = odeint(Harmonic_Equation_Object, Particles[0, :],
        #                          [Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']],
        #                          rtol=1e-9, atol=1e-10)

        # Add in the random noise component
        # White_Noise = Propagator_Inputs['White_Noise'][0, -1]
        # Scalar = Propagator_Inputs['Noise_Ensamble'][0]
        # Particle_series[-1, -1] = Particle_series[-1, -1] + Scalar * White_Noise
        # # Scale the noise component by the drawn parameter
        #
        # time_series, Particle_series = Particle_series[:, 0], Particle_series[:, 1]

    # First_Particle_Data = (time_series, Particle_series)
    #
    # Propagated_Inputs = Propagator_Inputs.copy()
    # # This is sloppy but parfor is angry if I do it another way
    # New_Noise = 1 - 2 * np.random.rand(Particles.shape[0], 1)
    # Propagated_Inputs['White_Noise'] = np.vstack(
    #     (Propagated_Inputs['White_Noise'], New_Noise))  # add a time step to the white noise when Propagating
        print("Dummy Propagated do nothing here")
    First_Particle_Data = Particles
    Propagated_Inputs = Propagator_Inputs
    time_series =  np.zeros(Particles.shape)
    return Particles, time_series, First_Particle_Data, Propagated_Inputs
