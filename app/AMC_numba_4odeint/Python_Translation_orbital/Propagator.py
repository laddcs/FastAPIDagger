# import numpy as np
# from scipy.integrate import odeint
# from joblib import Parallel, delayed
# import multiprocessing
# from numbalsoda import lsoda_sig, lsoda, dop853
# from numba import njit, cfunc
# import math 
# from pyatmos import coesa76
# from poliastro.core.perturbations import (
#     atmospheric_drag_exponential,
#     third_body,
#     J2_perturbation,
#     J3_perturbation
# )
# from poliastro.bodies import Earth, Moon
# from astropy import units as u
# from Python_Translation_orbital.gravitational_perturbations import gravitational_perturbations
# import const
# from Python_Translation_orbital.eci_2_ecef.precession import precess
# from Python_Translation_orbital.eci_2_ecef.nutation import nutation
# from Python_Translation_orbital.eci_2_ecef.sidereal import sidereal
# from Python_Translation_orbital.eci_2_ecef.polarm import polarm 
# import const
# from Python_Translation_orbital.eci_2_ecef.eci_2_ecef import eci_2_ecef
# from Python_Translation_orbital.eci_2_ecef.jDay import jday
# from Python_Translation_orbital.eci_2_ecef.BFC_2_eci import BFC_2_eci
# # 

# @cfunc(lsoda_sig)
# def rhs(t, x, xp, p):
#     xp[0] = x[3]
#     xp[1] = x[4]
#     xp[2] = x[5]
#     # xp[3] = ((-p[0] * x[0]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - p[1] + p[4] + p[7]
#     # xp[4] = ((-p[0] * x[1]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - p[2] + p[5] + p[8]
#     # xp[5] = ((-p[0] * x[2]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) - p[3] + p[6] + p[9]
#     xp[3] = ((-p[0] * x[0]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + p[1]
#     xp[4] = ((-p[0] * x[1]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + p[2]
#     xp[5] = ((-p[0] * x[2]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + p[3]





# @njit
# def test(funcptr, u0, t_eval, data1):
#     usol, success = lsoda(funcptr, u0, t_eval, data = data1, rtol=1e-11, atol=1e-12)
#     return usol

# def Propagate(Propagator_Inputs, Particles, rand_particle, jdt):
#     Final_Particle_Data = []
#     time_series = []

#     Propagated_Inputs = Propagator_Inputs

#     num_Particles = len(Particles)
#     num_dim = len(Particles[0])
#     Propagated_Particles = np.zeros( (num_Particles, num_dim) )
        
#     for index in range(num_Particles):
#         ttt = (jdt - 2451545.0)/36525.0
#         lod  =  0.0015563;  # Excess length of day in seconds
#         xp = 4.982575644867034e-07
#         yp = 1.213207451882125e-06
#         eqeterms = 2  # Terms for ast calculation

#         conv = const.pi / (180.0*3600.0)
#         ddpsi = -0.052195 * conv; #" to rad
#         ddeps = -0.003875 * conv

#         r_vec = np.zeros(3)

#         p0 = Particles[index][0]
#         p1 = Particles[index][1]
#         p2 = Particles[index][2]
#         p3 = Particles[index][3]
#         p4 = Particles[index][4]
#         p5 = Particles[index][5]
#         mu_E = 3.986004418e5
#         # rad = np.linalg.norm([p0, p1, p2])

#         r_eci = np.array([p0, p1, p2]) 
#         v_eci = np.array([p3, p4, p5])
#         r_ecef, v_ecef = eci_2_ecef(r_eci, v_eci, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)
#         rad = np.linalg.norm([r_eci[0], r_eci[1], r_eci[2]])
#         #------------------------Atmospheric Drag-----------------------#
#         dat = coesa76(rad - 6378) 

#         rho_v = dat.rho
#         rho_val = float(rho_v)*1e9
    
#         area = 0.0010428
#         mass = 140000
#         cD = 2.5
#         # bc = mass/(area*cD)

#         bc = 1/0.00009362


#         # ttt = (jdt - 2451545.0)/36525.0
#         # lod  =  0.0015563;  # Excess length of day in seconds
#         # # xp   = -0.140682 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
#         # # yp   =  0.333309 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
#         # xp = 4.982575644867034e-07
#         # yp = 1.213207451882125e-06
#         # eqeterms = 2  # Terms for ast calculation

#         # conv = const.pi / (180.0*3600.0)
#         # ddpsi = -0.052195 * conv; #" to rad
#         # ddeps = -0.003875 * conv

#         # r_eci = np.array([p0, p1, p2]) 
#         # v_eci = np.array([p3, p4, p5])
#         # r_ecef, v_ecef = eci_2_ecef(r_eci, v_eci, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)
    
#         # mag_vel = np.sqrt(v_ecef[0]**2 + v_ecef[1]**2 + v_ecef[2]**2)
#         v_ecef_mag = np.linalg.norm(v_ecef)
#         d_x = - 0.5*(1/bc)*rho_val*v_ecef[0]*v_ecef_mag 
#         d_y = - 0.5*(1/bc)*rho_val*v_ecef[1]*v_ecef_mag 
#         d_z = - 0.5*(1/bc)*rho_val*v_ecef[2]*v_ecef_mag 






#         #--------------------------------Gravity Perturbations--------------------------------#
#         r_vec[0] = r_ecef[0]
#         r_vec[1] = r_ecef[1]
#         r_vec[2] = r_ecef[2]

#         # r_vec[0] = p0
#         # r_vec[1] = p1
#         # r_vec[2] = p2

#         aJ = np.zeros(3)
#         aJ = gravitational_perturbations(mu_E, rad, r_vec)
#         # print('aJ: ', aJ[0], aJ[1], aJ[2])

#         a_BF = np.zeros(3)
#         # a_BF[0] = - d_x + aJ[0]
#         # a_BF[1] = - d_y + aJ[1]
#         # a_BF[2] = - d_z + aJ[2]

#         a_BF[0] = + d_x + aJ[0]
#         a_BF[1] = + d_y + aJ[1]
#         a_BF[2] = + d_z + aJ[2]
#         # a_BF[0] = - d_x 
#         # a_BF[1] = - d_y 
#         # a_BF[2] = - d_z 
#         a_eci = BFC_2_eci(r_ecef, v_ecef, a_BF, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)

#         # a_eci[0] = a_eci[0] + aJ[0]
#         # a_eci[1] = a_eci[1] + aJ[1]
#         # a_eci[2] = a_eci[2] + aJ[2]

#         j2 = J2_perturbation(1, np.array([p0, p1, p2, p3, p4, p5]), mu_E,J2=Earth.J2.value, R=Earth.R.to(u.km).value)
#         j3 = J3_perturbation(1, np.array([p0, p1, p2, p3, p4, p5]), mu_E,J3=Earth.J3.value, R=Earth.R.to(u.km).value)
#         # print('aJ----: ', j2[0]+j3[0], j2[1]+j3[1], j2[2]+j3[2])
#         # print('a_eci: ', a_eci[0], a_eci[1], a_eci[2])
#         # print('a_BF: ', a_BF[0], a_BF[1], a_BF[2])
#         # print('\n')
#         #-------------------------------------------------------------------------------------

#         funcptr = rhs.address # address to ODE function
#         # data = np.array([mu_E,d_x,d_y,d_z,j2[0],j2[1],j2[2],j3[0],j3[1],j3[2]])
#         data = np.array([mu_E,a_eci[0],a_eci[1],a_eci[2]])

#         t_eval = np.array([Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']])

#         # t_eval = np.linspace(Propagator_Inputs['Initial_Time'],  Propagator_Inputs['Final_Time'], 10001)

#         Integrator_Output = test(funcptr, Particles[index][:], t_eval, data)

      
#         Propagated_Particles[index][:] = Integrator_Output [-1][:]

#     if 'Track_First_Particle' in Propagator_Inputs.keys() and Propagator_Inputs['Track_First_Particle']:

#         ttt = (jdt - 2451545.0)/36525.0
#         lod  =  0.0015563;  # Excess length of day in seconds
#         xp = 4.982575644867034e-07
#         yp = 1.213207451882125e-06
#         eqeterms = 2  # Terms for ast calculation

#         conv = const.pi / (180.0*3600.0)
#         ddpsi = -0.052195 * conv; #" to rad
#         ddeps = -0.003875 * conv

#         time_series = np.linspace( Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time'])

#         mu_E = 3.986004418e5    
#         r_vec_1 = np.zeros(3)            
                
#         p1_0 = Particles[rand_particle][0]
#         p1_1 = Particles[rand_particle][1]
#         p1_2 = Particles[rand_particle][2]
#         p1_3 = Particles[rand_particle][3]
#         p1_4 = Particles[rand_particle][4]
#         p1_5 = Particles[rand_particle][5]


#         r_eci_1 = np.array([p1_0, p1_1, p1_2]) 
#         v_eci_1 = np.array([p1_3, p1_4, p1_5])
#         r_ecef_1, v_ecef_1 = eci_2_ecef(r_eci_1, v_eci_1, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)

#         # rad_1 = np.sqrt(p1_0**2 + p1_1**2 + p1_2**2)
#         # dat_1 = coesa76(rad_1 - 6378) 
#         rad_1 = np.sqrt(r_eci_1[0]**2 + r_eci_1[1]**2 + r_eci_1[2]**2)
#         dat_1 = coesa76(rad_1 - 6378) 
               
#         rho_v_1 = dat_1.rho
#         rho_val_1 = float(rho_v_1)*1e9
    
#         area = 0.0010428
#         mass = 200000
#         cD = 2.5
#         # bc = mass/(area*cD)
#         bc = 1/0.00009362

#         # ttt = (jdt - 2451545.0)/36525.0
#         # lod  =  0.0015563;  # Excess length of day in seconds
#         # # xp   = -0.140682 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
#         # # yp   =  0.333309 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
#         # xp = 4.982575644867034e-07
#         # yp = 1.213207451882125e-06
#         # eqeterms = 2  # Terms for ast calculation

#         # conv = const.pi / (180.0*3600.0)
#         # ddpsi = -0.052195 * conv; #" to rad
#         # ddeps = -0.003875 * conv

#         # r_eci_1 = np.array([p1_0, p1_1, p1_2]) 
#         # v_eci_1 = np.array([p1_3, p1_4, p1_5])
#         # r_ecef_1, v_ecef_1 = eci_2_ecef(r_eci_1, v_eci_1, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)

#         v_ecef_mag_1 = np.linalg.norm(v_ecef_1)
#         d_x_1 = -0.5*(1/bc)*rho_val_1*v_ecef_1[0]*v_ecef_mag_1 
#         d_y_1 = -0.5*(1/bc)*rho_val_1*v_ecef_1[1]*v_ecef_mag_1 
#         d_z_1 = -0.5*(1/bc)*rho_val_1*v_ecef_1[2]*v_ecef_mag_1 


        

#         # print("----", d_xx_1, d_yy_1, d_zz_1)

#         #--------------------------------Gravity Perturbations--------------------------------#
#         r_vec_1[0] = r_ecef_1[0]
#         r_vec_1[1] = r_ecef_1[1]
#         r_vec_1[2] = r_ecef_1[2]

#         aJ_1 = np.zeros(3)
#         aJ_1 = gravitational_perturbations(mu_E, rad_1, r_vec_1)
#         # print('aJ: ', aJ[0], aJ[1], aJ[2])

#         a_BF_1 = np.zeros(3)
#         a_BF_1[0] = + d_x_1 + aJ_1[0]
#         a_BF_1[1] = + d_y_1 + aJ_1[1]
#         a_BF_1[2] = + d_z_1 + aJ_1[2]
#         # a_BF_1[0] = - d_x_1 
#         # a_BF_1[1] = - d_y_1 
#         # a_BF_1[2] = - d_z_1 
#         # a_eci_1 = BFC_2_eci(a_BF_1, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)
#         a_eci_1 = BFC_2_eci(r_ecef_1, v_ecef_1, a_BF_1, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)

        
#         adrag = np.zeros(3)
#         adrag[0] = + d_x_1
#         adrag[1] = + d_y_1
#         adrag[2] = + d_z_1
#         adrag_eci_1 = BFC_2_eci(r_ecef_1, v_ecef_1, adrag, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)
#         a_drag = np.zeros(3)
#         a_drag[0] = - d_x_1
#         a_drag[1] = - d_y_1
#         a_drag[2] = - d_z_1
#         a_a_drag_eci_1 = BFC_2_eci(r_ecef_1, v_ecef_1, a_drag, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)

#         #-----------------------------#
#         r_vec_111 = np.zeros(3) 
#         r_vec_111[0] = p1_0
#         r_vec_111[1] = p1_1
#         r_vec_111[2] = p1_2

#         mag_vel_11 = np.sqrt(p1_3**2 + p1_4**2 + p1_5**2)
#         d_xx_1 = -0.5*(1/bc)*rho_val_1*p1_3*mag_vel_11
#         d_yy_1 = -0.5*(1/bc)*rho_val_1*p1_4*mag_vel_11 
#         d_zz_1 = -0.5*(1/bc)*rho_val_1*p1_5*mag_vel_11 

#         aJj_1 = np.zeros(3)
#         aJj_1 = gravitational_perturbations(mu_E, rad_1, r_vec_111)

#         a_BF_11 = np.zeros(3)
#         a_BF_11[0] = + d_xx_1 + aJj_1[0]
#         a_BF_11[1] = + d_yy_1 + aJj_1[1]
#         a_BF_11[2] = + d_zz_1 + aJj_1[2]

#         #-----------------------------#

#         print("r_eci_1----", r_eci_1[0], r_eci_1[1], r_eci_1[2])
#         print("v_eci_1----", v_eci_1[0], v_eci_1[1], v_eci_1[2])
#         print("grav----", aJj_1[0], aJj_1[1], aJj_1[2])
#         print("density---", rho_val_1)
#         print("altitude---", rad_1 - 6378)
#         print("after_minus_drag-----", -a_a_drag_eci_1[0], -a_a_drag_eci_1[1], -a_a_drag_eci_1[2])
#         print("before_minus_drag----", adrag_eci_1[0], adrag_eci_1[1], adrag_eci_1[2])
#         print("drag----", d_x_1, d_y_1, d_z_1)
#         print("eci----", a_BF_11[0], a_BF_11[1], a_BF_11[2])
#         print("ecef---", a_eci_1[0], a_eci_1[1], a_eci_1[2])
#         print("diff---", a_BF_11[0]-a_eci_1[0], a_BF_11[1]-a_eci_1[1], a_BF_11[2]-a_eci_1[2])
#         print("\n")
        

#         # a_eci_1[0] = a_eci_1[0] + aJ_1[0]
#         # a_eci_1[1] = a_eci_1[1] + aJ_1[1]
#         # a_eci_1[2] = a_eci_1[2] + aJ_1[2]


#         # j2_1 = J2_perturbation(1, np.array([p1_0, p1_1, p1_2, p1_3, p1_4, p1_5]), mu_E, J2=Earth.J2.value, R=Earth.R.to(u.km).value)
#         # j3_1 = J3_perturbation(1, np.array([p1_0, p1_1, p1_2, p1_3, p1_4, p1_5]), mu_E, J3=Earth.J3.value, R=Earth.R.to(u.km).value)

#         funcptr = rhs.address # address to ODE function
#         u0 = Particles[index][:] # Initial conditions
#         # data_1 = np.array([mu_E,d_x_1,d_y_1,d_z_1,j2_1[0],j2_1[1],j2_1[2],j3_1[0],j3_1[1],j3_1[2]])
#         data_1 = np.array([mu_E,a_eci_1[0],a_eci_1[1],a_eci_1[2]])

#         # t_eval_1 = np.linspace( Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time'])

#         t_eval_1 = np.array([Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']])

#         # t_eval_1 = np.linspace(Propagator_Inputs['Initial_Time'],  Propagator_Inputs['Final_Time'], 10001)
            
#         Integrator_Output_1 = test(funcptr, u0, t_eval_1, data_1)


#         Particle_series = Integrator_Output_1[:-1] #Want the entire time history

#         Final_Particle_Data = [time_series[:-1], Particle_series]
          
#         print("\n")

#     return Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs














# # import numpy as np
# # from scipy.integrate import odeint
# # from joblib import Parallel, delayed
# # import multiprocessing
# # from numbalsoda import lsoda_sig, lsoda, dop853
# # from numba import njit, cfunc
# # import math 
# # from pyatmos import coesa76
# # from poliastro.core.perturbations import (
# #     atmospheric_drag_exponential,
# #     third_body,
# #     J2_perturbation,
# #     J3_perturbation
# # )
# # from poliastro.bodies import Earth, Moon
# # from astropy import units as u
# # from Python_Translation_orbital.gravitational_perturbations import gravitational_perturbations
# # import const
# # from Python_Translation_orbital.eci_2_ecef.precession import precess
# # from Python_Translation_orbital.eci_2_ecef.nutation import nutation
# # from Python_Translation_orbital.eci_2_ecef.sidereal import sidereal
# # from Python_Translation_orbital.eci_2_ecef.polarm import polarm 
# # import const
# # from Python_Translation_orbital.eci_2_ecef.eci_2_ecef import eci_2_ecef
# # from Python_Translation_orbital.eci_2_ecef.jDay import jday
# # from Python_Translation_orbital.eci_2_ecef.BFC_2_eci import BFC_2_eci
# # # 



# # def dynamics(x, t, ax, ay, az):

# #     mu_E = 3.986004418e5
    
# #     xp = [0,0,0,0,0,0]
# #     xp[0] = x[3]
# #     xp[1] = x[4]
# #     xp[2] = x[5]

# #     # xp[3] = ((-mu_E * x[0]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + a_eci[0]
# #     # xp[4] = ((-mu_E * x[1]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + a_eci[1]
# #     # xp[5] = ((-mu_E * x[2]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + a_eci[2]

# #     sq = ( x[0]**2 + x[1]**2 + x[2]**2)**1.5

# #     xp[3] = ((-mu_E * x[0]) / (sq)) + ax
# #     xp[4] = ((-mu_E * x[1]) / (sq)) + ay
# #     xp[5] = ((-mu_E * x[2]) / (sq)) + az
# #     return xp


# # def dynamics_1(x_1, t, ax_1, ay_1, az_1):

# #     mu_E = 3.986004418e5
    
# #     xp_1 = [0,0,0,0,0,0]
# #     xp_1[0] = x_1[3]
# #     xp_1[1] = x_1[4]
# #     xp_1[2] = x_1[5]

# #     # xp[3] = ((-mu_E * x[0]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + a_eci[0]
# #     # xp[4] = ((-mu_E * x[1]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + a_eci[1]
# #     # xp[5] = ((-mu_E * x[2]) / (( x[0]**2 + x[1]**2 + x[2]**2)**1.5)) + a_eci[2]

# #     sq_1 = ( x_1[0]**2 + x_1[1]**2 + x_1[2]**2)**1.5

# #     xp_1[3] = ((-mu_E * x_1[0]) / (sq_1)) + ax_1
# #     xp_1[4] = ((-mu_E * x_1[1]) / (sq_1)) + ay_1
# #     xp_1[5] = ((-mu_E * x_1[2]) / (sq_1)) + az_1
 
# #     return xp_1





# # def Propagate(Propagator_Inputs, Particles, rand_particle, jdt):
# #     Final_Particle_Data = []
# #     time_series = []

# #     Propagated_Inputs = Propagator_Inputs

# #     num_Particles = len(Particles)
# #     num_dim = len(Particles[0])
# #     Propagated_Particles = np.zeros( (num_Particles, num_dim) )
        
# #     for index in range(num_Particles):
# #         ttt = (jdt - 2451545.0)/36525.0
# #         lod  =  0.0015563;  # Excess length of day in seconds
# #         # xp   = -0.140682 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
# #         # yp   =  0.333309 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
# #         xp = 4.982575644867034e-07
# #         yp = 1.213207451882125e-06
# #         eqeterms = 2  # Terms for ast calculation

# #         conv = const.pi / (180.0*3600.0)
# #         ddpsi = -0.052195 * conv; #" to rad
# #         ddeps = -0.003875 * conv

# #         r_vec = np.zeros(3)

# #         # print("----------------ooooooooooooo-----------------")
# #         p0 = Particles[index][0]
# #         p1 = Particles[index][1]
# #         p2 = Particles[index][2]
# #         p3 = Particles[index][3]
# #         p4 = Particles[index][4]
# #         p5 = Particles[index][5]
# #         mu_E = 3.986004418e5
# #         # rad = np.linalg.norm([p0, p1, p2])

# #         r_eci = np.array([p0, p1, p2]) 
# #         v_eci = np.array([p3, p4, p5])
# #         r_ecef, v_ecef = eci_2_ecef(r_eci, v_eci, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)
# #         rad = np.linalg.norm([r_eci[0], r_eci[1], r_eci[2]])
# #         #------------------------Atmospheric Drag-----------------------#
# #         dat = coesa76(rad - 6378) 

# #         rho_v = dat.rho
# #         rho_val = float(rho_v)*1e9
    
# #         area = 0.0010428
# #         mass = 140000
# #         cD = 2.5
# #         # bc = mass/(area*cD)

# #         bc = 1/0.00009362


# #         # ttt = (jdt - 2451545.0)/36525.0
# #         # lod  =  0.0015563;  # Excess length of day in seconds
# #         # # xp   = -0.140682 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
# #         # # yp   =  0.333309 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
# #         # xp = 4.982575644867034e-07
# #         # yp = 1.213207451882125e-06
# #         # eqeterms = 2  # Terms for ast calculation

# #         # conv = const.pi / (180.0*3600.0)
# #         # ddpsi = -0.052195 * conv; #" to rad
# #         # ddeps = -0.003875 * conv

# #         # r_eci = np.array([p0, p1, p2]) 
# #         # v_eci = np.array([p3, p4, p5])
# #         # r_ecef, v_ecef = eci_2_ecef(r_eci, v_eci, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)
    
# #         # mag_vel = np.sqrt(v_ecef[0]**2 + v_ecef[1]**2 + v_ecef[2]**2)
# #         v_ecef_mag = np.linalg.norm(v_ecef)
# #         # d_x = - 0.5*(1/bc)*rho_val*v_ecef[0]*v_ecef_mag 
# #         # d_y = - 0.5*(1/bc)*rho_val*v_ecef[1]*v_ecef_mag 
# #         # d_z = - 0.5*(1/bc)*rho_val*v_ecef[2]*v_ecef_mag 

# #         d_x = - 0.5*(1/bc)*rho_val*v_ecef[0]*v_ecef_mag 
# #         d_y = - 0.5*(1/bc)*rho_val*v_ecef[1]*v_ecef_mag 
# #         d_z = - 0.5*(1/bc)*rho_val*v_ecef[2]*v_ecef_mag 


# #         #--------------------------------Gravity Perturbations--------------------------------#
# #         r_vec[0] = r_ecef[0]
# #         r_vec[1] = r_ecef[1]
# #         r_vec[2] = r_ecef[2]

# #         # r_vec[0] = p0
# #         # r_vec[1] = p1
# #         # r_vec[2] = p2

# #         aJ = np.zeros(3)
# #         aJ = gravitational_perturbations(mu_E, rad, r_vec)
# #         # print('aJ: ', aJ[0], aJ[1], aJ[2])

# #         a_BF = np.zeros(3)
# #         # a_BF[0] = - d_x + aJ[0]
# #         # a_BF[1] = - d_y + aJ[1]
# #         # a_BF[2] = - d_z + aJ[2]

# #         a_BF[0] = + d_x + aJ[0]
# #         a_BF[1] = + d_y + aJ[1]
# #         a_BF[2] = + d_z + aJ[2]
# #         # a_BF[0] = - d_x 
# #         # a_BF[1] = - d_y 
# #         # a_BF[2] = - d_z 
# #         a_eci = BFC_2_eci(r_ecef, v_ecef, a_BF, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)

# #         # a_eci[0] = a_eci[0] + aJ[0]
# #         # a_eci[1] = a_eci[1] + aJ[1]
# #         # a_eci[2] = a_eci[2] + aJ[2]

# #         j2 = J2_perturbation(1, np.array([p0, p1, p2, p3, p4, p5]), mu_E,J2=Earth.J2.value, R=Earth.R.to(u.km).value)
# #         j3 = J3_perturbation(1, np.array([p0, p1, p2, p3, p4, p5]), mu_E,J3=Earth.J3.value, R=Earth.R.to(u.km).value)
# #         # print('aJ----: ', j2[0]+j3[0], j2[1]+j3[1], j2[2]+j3[2])
# #         # print('a_eci: ', a_eci[0], a_eci[1], a_eci[2])
# #         # print('a_BF: ', a_BF[0], a_BF[1], a_BF[2])
# #         # print('\n')
# #         #-------------------------------------------------------------------------------------

# #         Integrator_Output = test(funcptr, Particles[index][:], t_eval, data)

# #         Integrator_Output = odeint(dynamics, Particles[index][:], [Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']], args=(a_eci[0], a_eci[1], a_eci[2]),
# #                                           rtol=Propagator_Inputs['options']["rtol"], atol=Propagator_Inputs['options']["atol"],mxordn=12)

# #         Propagated_Particles[index][:] = Integrator_Output [-1][:]

# #     if 'Track_First_Particle' in Propagator_Inputs.keys() and Propagator_Inputs['Track_First_Particle']:

# #         ttt = (jdt - 2451545.0)/36525.0
# #         lod  =  0.0015563;  # Excess length of day in seconds
# #         # xp   = -0.140682 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
# #         # yp   =  0.333309 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
# #         xp = 4.982575644867034e-07
# #         yp = 1.213207451882125e-06
# #         eqeterms = 2  # Terms for ast calculation

# #         conv = const.pi / (180.0*3600.0)
# #         ddpsi = -0.052195 * conv; #" to rad
# #         ddeps = -0.003875 * conv

# #         time_series = np.linspace( Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time'])

# #         mu_E = 3.986004418e5    
# #         r_vec_1 = np.zeros(3)            
                
# #         p1_0 = Particles[rand_particle][0]
# #         p1_1 = Particles[rand_particle][1]
# #         p1_2 = Particles[rand_particle][2]
# #         p1_3 = Particles[rand_particle][3]
# #         p1_4 = Particles[rand_particle][4]
# #         p1_5 = Particles[rand_particle][5]


#         # r_eci_1 = np.array([p1_0, p1_1, p1_2]) 
#         # v_eci_1 = np.array([p1_3, p1_4, p1_5])
#         # r_ecef_1, v_ecef_1 = eci_2_ecef(r_eci_1, v_eci_1, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)

#         # # rad_1 = np.sqrt(p1_0**2 + p1_1**2 + p1_2**2)
#         # # dat_1 = coesa76(rad_1 - 6378) 
#         # rad_1 = np.sqrt(r_eci_1[0]**2 + r_eci_1[1]**2 + r_eci_1[0]**2)
#         # dat_1 = coesa76(rad_1 - 6378) 
               
#         # rho_v_1 = dat_1.rho
#         # rho_val_1 = float(rho_v_1)*1e9
    
#         # area = 0.0010428
#         # mass = 200000
#         # cD = 2.5
#         # # bc = mass/(area*cD)
#         # bc = 1/0.00009362

       

#         # v_ecef_mag_1 = np.linalg.norm(v_ecef_1)
#         # d_x_1 = -0.5*(1/bc)*rho_val_1*v_ecef_1[0]*v_ecef_mag_1 
#         # d_y_1 = -0.5*(1/bc)*rho_val_1*v_ecef_1[1]*v_ecef_mag_1 
#         # d_z_1 = -0.5*(1/bc)*rho_val_1*v_ecef_1[2]*v_ecef_mag_1 

#         # #--------------------------------Gravity Perturbations--------------------------------#
#         # r_vec_1[0] = r_ecef_1[0]
#         # r_vec_1[1] = r_ecef_1[1]
#         # r_vec_1[2] = r_ecef_1[2]

#         # # r_vec_1[0] = p1_0
#         # # r_vec_1[1] = p1_1
#         # # r_vec_1[2] = p1_2

#         # aJ_1 = np.zeros(3)
#         # aJ_1 = gravitational_perturbations(mu_E, rad_1, r_vec_1)
#         # # print('aJ: ', aJ[0], aJ[1], aJ[2])

#         # a_BF_1 = np.zeros(3)
#         # a_BF_1[0] = + d_x_1 + aJ_1[0]
#         # a_BF_1[1] = + d_y_1 + aJ_1[1]
#         # a_BF_1[2] = + d_z_1 + aJ_1[2]
#         # # a_BF_1[0] = - d_x_1 
#         # # a_BF_1[1] = - d_y_1 
#         # # a_BF_1[2] = - d_z_1 
#         # # a_eci_1 = BFC_2_eci(a_BF_1, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)
#         # a_eci_1 = BFC_2_eci(r_ecef_1, v_ecef_1, a_BF_1, ttt, jdt, lod, xp, yp, eqeterms, ddpsi, ddeps)

       
            

#         # Integrator_Output_1 = odeint(dynamics_1, Particles[index][:], [Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']], args=(a_eci_1[0], a_eci_1[1], a_eci_1[2]),
#         #                                   rtol=Propagator_Inputs['options']["rtol"], atol=Propagator_Inputs['options']["atol"],mxordn=12)
        
#         # print(Integrator_Output_1)

#         # Particle_series = Integrator_Output_1[:-1] #Want the entire time history

#         # Final_Particle_Data = [time_series[:-1], Particle_series]
          
#         # print("\n")

# # #     return Propagated_Particles, time_series, Final_Particle_Data, Propagated_Inputs



# # import numpy as np
# # from scipy.integrate import odeint
# # from numbalsoda import lsoda_sig, lsoda, dop853
# # from numba import njit, cfunc
# # import math 
# # from Python_Translation_orbital.EOM import Orbital_EquationofMotion
# # from poliastro.bodies import Earth, Moon
# # from astropy import units as u
# # # from Python_Translation_orbital.gravitational_perturbations import gravitational_perturbations
# # from Python_Translation_orbital.perturbations.Perturbations import perturbations


# # def Propagate(Propagator_Inputs, Particles, rand_particle, jdt):
# #     Final_Particle_Data = []
# #     time_series = []

# #     Propagated_Inputs = Propagator_Inputs
# #     mu_E = 3.986004418e5
# #     num_Particles = len(Particles)
# #     num_dim = len(Particles[0])
# #     Propagated_Particles = np.zeros( (num_Particles, num_dim) )
        
# #     for index in range(num_Particles):
# #         # data = np.array([mu_E, jdt])
# #         # t_eval = np.array([Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']])
# #         t_eval = np.linspace(Propagator_Inputs['Initial_Time'],  Propagator_Inputs['Final_Time'], 1001)

# #         Integrator_Output = test(funcptr, Particles[index][:], t_eval, data)
# #         # Integrator_Output = odeint(Orbital_EquationofMotion, Particles[index][:], t_eval, args=(mu_E, jdt),
# #         #                                   rtol=Propagator_Inputs['options']["rtol"], atol=Propagator_Inputs['options']["atol"],mxordn=12)
# #         Propagated_Particles[index][:] = Integrator_Output [-1][:]
        

# #     if 'Track_First_Particle' in Propagator_Inputs.keys() and Propagator_Inputs['Track_First_Particle']:
# #         # data_1 = np.array([mu_E, jdt])
# #         t_eval_1 = np.array([Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time']])
# #         # t_eval_1 = np.linspace(Propagator_Inputs['Initial_Time'],  Propagator_Inputs['Final_Time'], 10001)
            
# #         Integrator_Output_1 = test(funcptr, u0, t_eval_1, data_1)
# #         # time_series = np.linspace( Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time'], 1001)
# #         # Integrator_Output_1 = odeint(Orbital_EquationofMotion, Particles[rand_particle][:], time_series, args=(mu_E, jdt),
# #         #                                 rtol=Propagator_Inputs['options']["rtol"], atol=Propagator_Inputs['options']["atol"], full_output=True)[:2]
# #         Particle_series = Integrator_Output_1[:-1] #Want the entire time history
# #         Final_Particle_Data = Particle_series
# #         Final_Particle_time_Data = time_series[:-1]
# #         print("\n")

# #     # Final_Particle_Data = np.array([Final_Particle_Data])

# #     return Propagated_Particles, time_series, Final_Particle_Data, Final_Particle_time_Data, Propagated_Inputs























import numpy as np
from scipy.integrate import odeint
from numbalsoda import lsoda_sig, lsoda, dop853
from numba import njit, cfunc
import math 
from Python_Translation_orbital.EOM import Orbital_EquationofMotion
from poliastro.bodies import Earth, Moon
from astropy import units as u
# from Python_Translation_orbital.gravitational_perturbations import gravitational_perturbations
from Python_Translation_orbital.perturbations.Perturbations import perturbations


def Propagate(Propagator_Inputs, Particles, rand_particle, jdt, B_C):
    Final_Particle_Data = []
    time_series = []

    Propagated_Inputs = Propagator_Inputs
    mu_E = 3.986004418e5
    num_Particles = len(Particles)
    num_dim = len(Particles[0])
    num_array_size = 1000*5
    Propagated_Particles = np.zeros( (num_Particles, num_dim) )
    Propagated_Particles_array = []
    id_n = []
    pa_x = []
    pa_y = []
    pa_z = []
    pa_vx = []
    pa_vy = []
    pa_vz = []
    # Propagated_Particles = np.zeros( (num_Particles, num_dim) )

    # num_array_size = 1001
    time_series = np.linspace( Propagator_Inputs['Initial_Time'], Propagator_Inputs['Final_Time'], num_array_size)
    print("Propagator_Inputs_Initial_Time: ", Propagator_Inputs['Initial_Time'])
    t_diff = (Propagator_Inputs['Final_Time'] - Propagator_Inputs['Initial_Time'])/(num_array_size-1)
        
    for index in range(num_Particles):

        t_diff = (Propagator_Inputs['Final_Time'] - Propagator_Inputs['Initial_Time'])/(num_array_size-1)

        bol = 0
        t_zero = Propagator_Inputs['Initial_Time']
        Integrator_Output = odeint(Orbital_EquationofMotion, Particles[index][:], time_series, args=(mu_E, jdt, t_diff, bol, t_zero, B_C),
                                          rtol=Propagator_Inputs['options']["rtol"], atol=Propagator_Inputs['options']["atol"],mxordn=12)
        
        # print('rows: ', len(Integrator_Output[:-1,0]))
        # print('columns: ', len(Integrator_Output[0,:-1][0]))

        dfdfn = np.transpose((index+1)*np.ones(num_array_size-1))
        id_n = np.append(id_n, dfdfn)

        pa_x = np.append(pa_x, Integrator_Output [:-1,0])
        pa_y = np.append(pa_y, Integrator_Output [:-1,1])
        pa_z = np.append(pa_z, Integrator_Output [:-1,2])
        pa_vx = np.append(pa_vx, Integrator_Output [:-1,3])
        pa_vy = np.append(pa_vy, Integrator_Output [:-1,4])
        pa_vz = np.append(pa_vz, Integrator_Output [:-1,5])

        # pa = np.array([np.transpose(id_n), Integrator_Output [:-1,0], Integrator_Output [:-1,1], Integrator_Output [:-1,2], Integrator_Output [:-1,3], Integrator_Output [:-1,4], Integrator_Output [:-1,5]])
        # print("pa: ", pa)
        # Propagated_Particles = np.append(Propagated_Particles,pa)
        Propagated_Particles[index][:] = Integrator_Output [-1][:]

        # len(Integrator_Output[:-1])


        # print('rows: ', len(Integrator_Output[:-1]))
        # print('columns: ', len(Integrator_Output[:-1][0]))

        # print("Particle_series-----------------: ", Integrator_Output[-1][:])
    Propagated_Particles_array = np.array([id_n, pa_x, pa_y, pa_z, pa_vx, pa_vy, pa_vz])
    Propagated_Particles_array = Propagated_Particles_array.T
    # print('rows: ', len(Propagated_Particles))
    # print('columns: ', len(Propagated_Particles[0]))
    # print("Propagated_Particles-----------------: ", Propagated_Particles)

    if 'Track_First_Particle' in Propagator_Inputs.keys() and Propagator_Inputs['Track_First_Particle']:
       
        print('rand_particle: ',  rand_particle)

        # print("jdt---------------------------: ", jdt)
        # print("Particles[rand_particle][:]---------------------------: ", Particles[rand_particle][:])
        bol = 1
        t_zero = Propagator_Inputs['Initial_Time']
        Integrator_Output_1 = odeint(Orbital_EquationofMotion, Particles[rand_particle][:], time_series, args=(mu_E, jdt, t_diff, bol, t_zero, B_C),
                                        rtol=Propagator_Inputs['options']["rtol"], atol=Propagator_Inputs['options']["atol"],mxordn=12)
        Particle_series = Integrator_Output_1[:-1] #Want the entire time history
        Final_Particle_Data = Particle_series
        Final_Particle_time_Data = time_series[:-1]
        # print("Particle_series-----------------------------------------------------------: \n", Integrator_Output_1[-1])
        print("\n")
        Final_Particle_Data = [time_series[:-1], Particle_series]

   

    return Propagated_Particles, time_series, Final_Particle_Data, Final_Particle_time_Data, Propagated_Inputs, Propagated_Particles_array

