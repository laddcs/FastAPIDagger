import numpy as np
from scipy.integrate import odeint
from joblib import Parallel, delayed
import multiprocessing
from numbalsoda import lsoda_sig, lsoda, dop853
from numba import njit, cfunc
import math 
from pyatmos import coesa76
from poliastro.core.perturbations import (
    atmospheric_drag_exponential,
    third_body,
    J2_perturbation,
    J3_perturbation
)
from poliastro.bodies import Earth, Moon
from astropy import units as u
# 
# @cfunc(lsoda_sig)

# class Propagator:
#     def __init__(self, num_processes=24):
#         self.num_processes = num_processes

#     #Default value here
#     Default_Integrator = False
#     Alternative_Propagator_Function  =  lambda x, y: x
#     Propagator_Inputs = { }

        
#     def __init__(self, integrator_bool=True, *args):
#         self.Default_Integrator = integrator_bool
#         self.Alternative_Propagator_Function = lambda x, y: x

#         #This needs to exist, don't do this above as Propagate should never be called without inializagin class
#         #self.Propagator_Inputs['Track_First_Particle'] = False
#         if args:
#             self.Alternative_Propagator_Function = args[0]
#             if len(args) > 1:
#                 self.Propagator_Inputs = args[1]

#     #Sets the Propegator inputs to a specific passed value
#     def set_Propegator_Inputs( self, Given_Prop_Inputs ):
#         self.Propagator_Inputs = Given_Prop_Inputs 

#     def Propagate(self, Propagator_Inputs, Particles):
#         Final_Particle_Data = []
#         time_series = []
#         Propagated_Inputs = Propagator_Inputs
        
        
#         if self.Default_Integrator:
#             num_Particles = len(Particles)
#             num_dim = len(Particles[0])
#             Propagated_Particles = np.zeros( (num_Particles, num_dim) )
        
                

            
#             for index in range(num_Particles):

#                 # Integrator_Output = odeint(Propagator_Inputs['Equations_of_Motion'], Particles[index][:], [Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']],
#                 #                           rtol=Propagator_Inputs['options']["rtol"], atol=Propagator_Inputs['options']["atol"],mxordn=12)

#                 # print("Integrator_Output", Integrator_Output)
#               #  Last row of output is final position of particle
              
#                 Integrator_Output, success = lsoda(Propagator_Inputs['Equations_of_Motion'], Particles[index][:], [Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']], rtol=1.e-8,atol=1.e-8)
                
                
#                 Propagated_Particles[index][:] = Integrator_Output [-1][:]

#             #Wan tto make sure option exisits, and is selected
#             if 'Track_First_Particle' in Propagator_Inputs.keys() and Propagator_Inputs['Track_First_Particle']:
#                 time_series = np.linspace( Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time'])
#                 Integrator_Output_1, Integrator_Output_2 = odeint(Propagator_Inputs['Equations_of_Motion'],
#                                                       Particles[0][:], time_series,
#                                                         rtol=Propagator_Inputs['options']["rtol"],
#                                                         atol=Propagator_Inputs['options']["atol"],
#                                                       full_output=True)[:2]
#                 Particle_series = Integrator_Output_1 #Want the entire time history
#                 # print("Integrator_Output", Integrator_Output_1)

#                 Final_Particle_Data = [time_series, Particle_series]
#                 # Final_Particle_Data_only = [time_series[-1], Particle_series[-1][:]]
#                 # print('Final_Particle_Data', Final_Particle_Data)
#                 # print('Final_Particle_Data_only', Final_Particle_Data_only)
#                 #Last value of particle's position should match the position given in the ensamble
#                 #Integration error creeps in, want to make sure this is within specified bounds
               
#                 # assert abs( Particle_series[-1][0] - Propagated_Particles[0][0] ) < 1000000* (Propagated_Inputs['Final_Time'] - Propagated_Inputs['Initial_Time']) *Propagator_Inputs['options']["atol"]
#                 print("\n")
#         else:
#             Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = \
#                 self.Alternative_Propagator_Function(Propagator_Inputs, Particles)

#         return Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs




@cfunc(lsoda_sig)
def rhs(t, x, xp, p):
    xp[0] = x[3]
    xp[1] = x[4]
    xp[2] = x[5]
    xp[3] = ((-p[0] * x[0]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - 0*p[1] - 0*(p[4] + p[7])
    xp[4] = ((-p[0] * x[1]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - 0*p[2] - 0*(p[5] + p[8])
    xp[5] = ((-p[0] * x[2]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - 0*p[3] - 0*(p[6] + p[9])


# funcptr = rhs.address

@njit
def test(funcptr, u0, t_eval, data1):
    usol, success = lsoda(funcptr, u0, t_eval, data = data1, rtol=1e-11, atol=1e-12)
    return usol
# @njit
def Propagate(Propagator_Inputs, Particles, rand_particle):
    Final_Particle_Data = []
    time_series = []
    Propagated_Inputs = Propagator_Inputs
        
    # if Default_Integrator:
    num_Particles = len(Particles)
    num_dim = len(Particles[0])
    Propagated_Particles = np.zeros( (num_Particles, num_dim) )
        
    for index in range(num_Particles):
        p0 = Particles[index][0]
        p1 = Particles[index][1]
        p2 = Particles[index][2]
        p3 = Particles[index][3]
        p4 = Particles[index][4]
        p5 = Particles[index][5]
        mu_E = 3.986004418e5
        rad = np.sqrt(p0**2 + p1**2 + p2**2)
        # print('coesa76(rad - 6378)------', coesa76(rad - 6378))

        dat = coesa76(rad - 6378) 

                # print('Current_time_index------',Current_time_index)

        rho_v = dat.rho
        rho_val = float(rho_v)*1e9
    
        area = 0.0010428
        mass = 200000
        cD = 2.5
        bc = mass/(area*cD)
    
        mag_vel = np.sqrt(p3**2 + p4**2 + p5**2 )
        d_x = 0.5*(1/bc)*rho_val*p3*mag_vel * 1
        d_y = 0.5*(1/bc)*rho_val*p4*mag_vel * 1
        d_z = 0.5*(1/bc)*rho_val*p5*mag_vel * 1
        j2 = J2_perturbation(1, np.array([p0, p1, p2, p3, p4, p5]), mu_E,J2=Earth.J2.value, R=Earth.R.to(u.km).value)
        j3 = J3_perturbation(1, np.array([p0, p1, p2, p3, p4, p5]), mu_E,J3=Earth.J3.value, R=Earth.R.to(u.km).value)

    
        funcptr = rhs.address # address to ODE function
            # u0 = Particles[index][:] # Initial conditions
        data = np.array([mu_E,d_x,d_y,d_z,j2[0],j2[1],j2[2],j3[0],j3[1],j3[2]])

        t_eval = np.array([Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']])

            # Integrator_Output, success = lsoda(Propagator_Inputs['Equations_of_Motion'], Particles[index][:], t_eval, data, rtol=1.e-11,atol=1.e-12)
                
        # Integrator_Output, success = lsoda(funcptr, Particles[index][:], t_eval, data = data, rtol=1e-11, atol=1e-12)
        Integrator_Output = test(funcptr, Particles[index][:], t_eval, data)

        Propagated_Particles[index][:] = Integrator_Output [-1][:]


            # usol, success = lsoda(funcptr, u0, t_eval, data = data1, rtol=1e-11, atol=1e-12)
            # return usol

            #Wan tto make sure option exisits, and is selected

    if 'Track_First_Particle' in Propagator_Inputs.keys() and Propagator_Inputs['Track_First_Particle']:
        time_series = np.linspace( Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time'])

            # Integrator_Output_1, Integrator_Output_2 = odeint(Propagator_Inputs['Equations_of_Motion'],
            #                                           Particles[0][:], time_series,
            #                                             rtol=Propagator_Inputs['options']["rtol"],
            #                                             atol=Propagator_Inputs['options']["atol"],
            #                                           full_output=True)[:2]

            # rand_particle = random.randint(1, param['Initial_Ensamble_size'])

        mu_E = 3.986004418e5                
                
        p1_0 = Particles[rand_particle][0]
        p1_1 = Particles[rand_particle][1]
        p1_2 = Particles[rand_particle][2]
        p1_3 = Particles[rand_particle][3]
        p1_4 = Particles[rand_particle][4]
        p1_5 = Particles[rand_particle][5]

        rad_1 = np.sqrt(p1_0**2 + p1_1**2 + p1_2**2)
        dat_1 = coesa76(rad_1 - 6378) 
               
        rho_v_1 = dat_1.rho
        rho_val_1 = float(rho_v_1)*1e9
    
        area = 0.0010428
        mass = 200000
        cD = 2.5
        bc = mass/(area*cD)
    
        mag_vel_1 = np.sqrt(p1_3**2 + p1_4**2 + p1_5**2)
        d_x_1 = 0.5*(1/bc)*rho_val_1*p1_3*mag_vel_1 * 10
        d_y_1 = 0.5*(1/bc)*rho_val_1*p1_4*mag_vel_1 * 10
        d_z_1 = 0.5*(1/bc)*rho_val_1*p1_5*mag_vel_1 * 10

        j2_1 = J2_perturbation(1, np.array([p1_0, p1_1, p1_2, p1_3, p1_4, p1_5]), mu_E, J2=Earth.J2.value, R=Earth.R.to(u.km).value)
        j3_1 = J3_perturbation(1, np.array([p1_0, p1_1, p1_2, p1_3, p1_4, p1_5]), mu_E, J3=Earth.J3.value, R=Earth.R.to(u.km).value)

        funcptr = rhs.address # address to ODE function
        u0 = Particles[index][:] # Initial conditions
        data_1 = np.array([mu_E,d_x_1,d_y_1,d_z_1,j2_1[0],j2_1[1],j2_1[2],j3_1[0],j3_1[1],j3_1[2]])

        t_eval_1 = np.linspace( Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time'])
            

        Integrator_Output_1 = test(funcptr, u0, t_eval_1, data_1)

        Particle_series = Integrator_Output_1 #Want the entire time history
                # print("Integrator_Output", Integrator_Output_1)

        Final_Particle_Data = [time_series, Particle_series]
          
        print("\n")
        # else:
        #     Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = \
        #         Alternative_Propagator_Function(Propagator_Inputs, Particles)

    return Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs


