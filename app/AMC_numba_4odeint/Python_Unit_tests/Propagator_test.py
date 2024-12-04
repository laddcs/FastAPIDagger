#Standard Propagator use case
import sys
sys.path.insert(1, r'C:\Users\nheml\Repos\AMC')
from Python_Translation.Propagator import Propagator
from Python_Translation.WithinEpsilon import WithinEpsilon
from scipy.integrate import odeint
import numpy as np
import math 

import matplotlib.pyplot as plt


#Example functions that returns dy/dt
def exp_decay_ode(y,t):
    k = 0.3
    dydt = -k * y
    return dydt

def Harmonic_EquationofMotion(x,t):
    k = 1
    xp = [0,0]
    xp[0] = x[1]
    xp[1] = -k * x[0]
    return xp





eps = sys.float_info.epsilon
#Propagator_Inputs['options '] = odeset('RelTol', 1e-9, 'AbsTol', 1e-10);
#Propagator_Inputs.Equations_of_Motion = @ Harmonic_EquationofMotion;
Propagator_Inputs = {}
Propagator_Inputs['Track_First_Particle'] = True
Propagator_Inputs['Initial_Time']= 0
Propagator_Inputs['Final_Time']  = 20

Propagator_Inputs['options'] = { "rtol" : 1e-9, "atol" : 1e-10, } 

Propagator_Object = Propagator( True )
Propagator_Object.set_Propegator_Inputs(Propagator_Inputs)

#Particles  = [0.1, 0.2, 0.3, 0.4, 0.5]

#Propogate A particle forward in time and verify plot of positions
Propagator_Inputs['Equations_of_Motion'] = exp_decay_ode
# initial condition
Particles  = [[5]]

# solve ODE
t = np.linspace(Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time'])
y = odeint(exp_decay_ode,Particles[0],t)

#Run analgous Propaget soltuion:
Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = Propagator_Object.Propagate( Propagator_Inputs, Particles)
#print( Propagated_Particles[-1][-1] - y[-1][-1] )
#The tollerance here is the same standard as the ode integrator
#Any higher and the integrator will not be simulating accuratly enough to gurantee match
assert WithinEpsilon(Propagated_Particles[-1][-1], y[-1][-1] , Propagator_Inputs['options']['atol'] *10 )

# plot results for comparison and debuging (if warrented)
if False:
    plt.plot(t,y,color = 'red')
    plt.xlabel('time')
    plt.ylabel('y(t)')
    plt.title("Straight odeint and Prop Particle curves")
    #plt.show()

    plt.plot(time_series, Final_Particle_Data[1], 'blue')
    #plt.title("Prop Particles")
    plt.show()

    plt.figure(2)
    plt.xlabel('time')
    plt.ylabel('Diff')
    plt.title("Difference of curves")
    #plt.show()

    plt.plot(time_series, y-Final_Particle_Data[1], 'blue')
    #plt.title("Prop Particles")
    plt.show()

print("Finished Case 1")






#check match between track and no track case
Propagator_Inputs['Track_First_Particle'] = False
Particles  = [[5]]
Untracked_Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = Propagator_Object.Propagate( Propagator_Inputs, Particles)
assert WithinEpsilon(Propagated_Particles[-1][-1], Untracked_Propagated_Particles[-1][-1] , Propagator_Inputs['options']['atol'] )
print("Finished Case 2")


#Case 3
Particles  = [[1,0]]
Propagator_Inputs['Track_First_Particle'] = True
Propagator_Inputs['Initial_Time']= 0
Propagator_Inputs['Final_Time']  = np.pi * 2 
#t = np.linspace(Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time'])
#y = odeint(Harmonic_EquationofMotion, [1,0] ,t)

Propagator_Inputs['Equations_of_Motion'] = Harmonic_EquationofMotion
Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = Propagator_Object.Propagate( Propagator_Inputs, Particles)

# plot results for comparison and debuging (if warrented)
if False:
    plt.plot(time_series, Final_Particle_Data[1], 'blue')
    plt.title("Prop Particles")
    plt.show()

#Due to the period lenght we should return to the original values [\pm some integration error]
assert WithinEpsilon(Propagated_Particles[-1][0], 1 , 100*Propagator_Inputs['options']['atol'] )
assert WithinEpsilon(Propagated_Particles[-1][1], 0 , 100*Propagator_Inputs['options']['atol'] )
print("Finished Case 3")


#Case 4 One additional particle, check different values
Particles  = [[1.1,0.1], [1,0]]
Propagator_Inputs['Track_First_Particle'] = True
Propagator_Inputs['Initial_Time']= 0
Propagator_Inputs['Final_Time']  = np.pi * 2  
Propagator_Inputs['Equations_of_Motion'] = Harmonic_EquationofMotion
Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = Propagator_Object.Propagate( Propagator_Inputs, Particles)

# plot results for comparison and debuging (if warrented)
if False:
    plt.plot(time_series, Final_Particle_Data[1], 'blue')
    plt.title("Prop Particles")
    plt.show()

#Due to the period lenght we should return to the original values [\pm some integration error]
assert WithinEpsilon(Propagated_Particles[0][0], 1.1 , 100*Propagator_Inputs['options']['atol'] )
assert WithinEpsilon(Propagated_Particles[0][1], 0.1 , 100*Propagator_Inputs['options']['atol'] )

assert WithinEpsilon(Propagated_Particles[-1][0], 1 , 100*Propagator_Inputs['options']['atol'] )
assert WithinEpsilon(Propagated_Particles[-1][1], 0 , 100*Propagator_Inputs['options']['atol'] )
print("Finished Case 4")



#Case 5 many additional particles
Particles  = np.random.randint(5, size= (10,2))
Particles = np.append(Particles,np.array([ [3,4], [1,0] ]), axis=0)
Propagator_Inputs['Track_First_Particle'] = True
Propagator_Inputs['Initial_Time']= 0
Propagator_Inputs['Final_Time']  = np.pi * 2  
Propagator_Inputs['Equations_of_Motion'] = Harmonic_EquationofMotion
Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = Propagator_Object.Propagate( Propagator_Inputs, Particles)

# plot results for comparison and debuging (if warrented)
if False:
    plt.plot(time_series, Final_Particle_Data[1], 'blue')
    plt.title("Prop Particles")
    plt.show()

#Due to the period lenght we should return to the original values [\pm some integration error]
assert WithinEpsilon(Propagated_Particles[-1][0], 1 , 100*Propagator_Inputs['options']['atol'] )
assert WithinEpsilon(Propagated_Particles[-1][1], 0 , 100*Propagator_Inputs['options']['atol'] )
print("Finished Case 5")


#Case 6 many identical particles
num_particles = 2000
Particles  = [ [1,0] for val in range(num_particles)]
Propagator_Inputs['Track_First_Particle'] = True
Propagator_Inputs['Initial_Time']= 0
Propagator_Inputs['Final_Time']  = np.pi * 2  
Propagator_Inputs['Equations_of_Motion'] = Harmonic_EquationofMotion
Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = Propagator_Object.Propagate( Propagator_Inputs, Particles)

# plot results for comparison and debuging (if warrented)
if False:
    plt.plot(time_series, Final_Particle_Data[1], 'blue')
    plt.title("Prop Particles")
    plt.show()

#Due to the period lenght we should return to the original values [\pm some integration error]
assert WithinEpsilon(Propagated_Particles[-1][0], 1 , 100*Propagator_Inputs['options']['atol'] )
assert WithinEpsilon(Propagated_Particles[-1][1], 0 , 100*Propagator_Inputs['options']['atol'] )

#All particles with same dynamics should reporduce same values
for index in range(num_particles):
    assert WithinEpsilon(Propagated_Particles[index][0], 1 , 100*Propagator_Inputs['options']['atol'] )
    assert WithinEpsilon(Propagated_Particles[index][1], 0 , 100*Propagator_Inputs['options']['atol'] )
print("Finished Case 6")


#Case 7 many identical particles
num_particles = 2000
Particles  = [ [1,0] for val in range(num_particles)]
Propagator_Inputs['Track_First_Particle'] = True
Propagator_Inputs['Initial_Time']= 0
#Adjust period so now we flip values
Propagator_Inputs['Final_Time']  = np.pi 
Propagator_Inputs['Equations_of_Motion'] = Harmonic_EquationofMotion
Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = Propagator_Object.Propagate( Propagator_Inputs, Particles)

# plot results for comparison and debuging (if warrented)
if False:
    plt.plot(time_series, Final_Particle_Data[1], 'blue')
    plt.title("Prop Particles")
    plt.show()

#All particles with same dynamics should reporduce same values
for index in range(num_particles):
    #Half period gives -1
    assert WithinEpsilon(Propagated_Particles[index][0], -1 , 100*Propagator_Inputs['options']['atol'] )
    assert WithinEpsilon(Propagated_Particles[index][1], 0 , 100*Propagator_Inputs['options']['atol'] )
print("Finished Case 7")


#Case 8 many non identical particles
num_particles = 2000
Particles  = [ [-val,val ] for val in range(num_particles)]
Propagator_Inputs['Track_First_Particle'] = True
Propagator_Inputs['Initial_Time']= 0
#Adjust period so now we flip values
Propagator_Inputs['Final_Time']  = np.pi 
Propagator_Inputs['Equations_of_Motion'] = Harmonic_EquationofMotion
Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = Propagator_Object.Propagate( Propagator_Inputs, Particles)

# plot results for comparison and debuging (if warrented)
if False:
    plt.plot(time_series, Final_Particle_Data[1], 'blue')
    plt.title("Prop Particles")
    plt.show()

#All particles with same dynamics should reporduce same values
for index in range(num_particles):
    #Half period gives -1
    assert WithinEpsilon(Propagated_Particles[index][0], index, 0.01)
    assert WithinEpsilon(Propagated_Particles[index][1], -index , 0.01)
print("Finished Case 8")


#Case 9 many non identical particles
num_particles = 2000
Particles  = [ [0,val ] for val in range(num_particles)]
Propagator_Inputs['Track_First_Particle'] = True
Propagator_Inputs['Initial_Time']= 0
#Adjust period so now we flip values
Propagator_Inputs['Final_Time']  = np.pi /2
Propagator_Inputs['Equations_of_Motion'] = Harmonic_EquationofMotion
Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs = Propagator_Object.Propagate( Propagator_Inputs, Particles)

# plot results for comparison and debuging (if warrented)
if False:
    plt.plot(time_series, Final_Particle_Data[1], 'blue')
    plt.title("Prop Particles")
    plt.show()

#All particles with same dynamics should reporduce same values
for index in range(num_particles):
    #Half period gives -1
    assert WithinEpsilon(Propagated_Particles[index][0], index, 0.01)
    assert WithinEpsilon(Propagated_Particles[index][1], 0, 0.01)
print("Finished Case 9")




#THe goal from here is to do the same as above but with an Alt_Propegator
#For each of these cases



print("Finished Unit Test Propagator")




