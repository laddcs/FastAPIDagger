import numpy as np
from scipy.integrate import odeint
from joblib import Parallel, delayed
import multiprocessing


class Propagator:
    def __init__(self, num_processes=24):
        self.num_processes = num_processes

    #Default value here
    Default_Integrator = False
    Alternative_Propagator_Function  =  lambda x, y: x
    Propagator_Inputs = { }

        
    def __init__(self, integrator_bool=True, *args):
        self.Default_Integrator = integrator_bool
        self.Alternative_Propagator_Function = lambda x, y: x

        #This needs to exist, don't do this above as Propagate should never be called without inializagin class
        #self.Propagator_Inputs['Track_First_Particle'] = False
        if args:
            self.Alternative_Propagator_Function = args[0]
            if len(args) > 1:
                self.Propagator_Inputs = args[1]

    #Sets the Propegator inputs to a specific passed value
    def set_Propegator_Inputs( self, Given_Prop_Inputs ):
        self.Propagator_Inputs = Given_Prop_Inputs 

    def Propagate(self, Propagator_Inputs, Particles):
        Final_Particle_Data = []
        time_series = []
        Propagated_Inputs = Propagator_Inputs
        
        
        if self.Default_Integrator:
            num_Particles = len(Particles)
            num_dim = len(Particles[0])
            Propagated_Particles = np.zeros( (num_Particles, num_dim) )
        
                

            
            for index in range(num_Particles):

                Integrator_Output = odeint(Propagator_Inputs['Equations_of_Motion'], Particles[index][:], [Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']],
                                          rtol=Propagator_Inputs['options']["rtol"], atol=Propagator_Inputs['options']["atol"],mxordn=12)

                # print("Integrator_Output", Integrator_Output)
              #  Last row of output is final position of particle
                Propagated_Particles[index][:] = Integrator_Output [-1][:]

            #Wan tto make sure option exisits, and is selected
            if 'Track_First_Particle' in Propagator_Inputs.keys() and Propagator_Inputs['Track_First_Particle']:
                time_series = np.linspace( Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time'])
                Integrator_Output_1, Integrator_Output_2 = odeint(Propagator_Inputs['Equations_of_Motion'],
                                                      Particles[0][:], time_series,
                                                        rtol=Propagator_Inputs['options']["rtol"],
                                                        atol=Propagator_Inputs['options']["atol"],
                                                      full_output=True)[:2]
                Particle_series = Integrator_Output_1 #Want the entire time history
                # print("Integrator_Output", Integrator_Output_1)

                Final_Particle_Data = [time_series, Particle_series]
                # Final_Particle_Data_only = [time_series[-1], Particle_series[-1][:]]
                # print('Final_Particle_Data', Final_Particle_Data)
                # print('Final_Particle_Data_only', Final_Particle_Data_only)
                #Last value of particle's position should match the position given in the ensamble
                #Integration error creeps in, want to make sure this is within specified bounds
               
                # assert abs( Particle_series[-1][0] - Propagated_Particles[0][0] ) < 1000000* (Propagated_Inputs['Final_Time'] - Propagated_Inputs['Initial_Time']) *Propagator_Inputs['options']["atol"]
                print("\n")
        else:
            Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = \
                self.Alternative_Propagator_Function(Propagator_Inputs, Particles)

        return Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs


