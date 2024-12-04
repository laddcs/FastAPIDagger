import numpy as np
from scipy.integrate import odeint
from scipy.stats import norm
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from Python_Translation_orbital.lhsu import lhsu
from Python_Translation_orbital.simAnneal.total_discrepancy_Compute import total_discrepancy_compute
from Python_Translation_orbital.Phase_Space_Map import Phase_Space_Map
from Python_Translation_orbital.RMSBootstrapSTD import RMSBootstrapSTD
from Python_Translation_orbital.Particle_Addition_Common import Particle_Addition_Common
import time
from pyatmos import coesa76
from Python_Translation_orbital.eci_2_ecef.precession import precess
from Python_Translation_orbital.eci_2_ecef.nutation import nutation
from Python_Translation_orbital.eci_2_ecef.sidereal import sidereal
from Python_Translation_orbital.eci_2_ecef.polarm import polarm 
import const
from Python_Translation_orbital.eci_2_ecef.eci_2_ecef import eci_2_ecef
from Python_Translation_orbital.eci_2_ecef.jDay import jday
from matplotlib.patches import Ellipse
import matplotlib.transforms as transforms
from Python_Translation_orbital.utils.coord_transforms import ecef_to_geodetic
from Python_Translation_orbital.utils.PCstats import calculate_centroid, calculate_covariance_matrix
from numbalsoda import lsoda_sig, lsoda, dop853
from numba import njit, cfunc
import random
from Python_Translation_orbital.Propagator import Propagate
from datetime import datetime
from Python_Translation_orbital.gravitational_perturbations import gravitational_perturbations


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

# funcptr = rhs.address

def plot_lat_lon_confidence(ecef_coords_km):
    # ecef_coords_km = np.loadtxt(file_path, delimiter=',')
    geodetic_coords_km = ecef_to_geodetic(ecef_coords_km)

    # Extract the first two columns (latitude and longitude)
    lat_lon_matrix = geodetic_coords_km[:, :2]

    np.savetxt('lat_lon_matrix.txt', lat_lon_matrix, delimiter=',',fmt='%f')

    mean_stat = calculate_centroid(lat_lon_matrix)
    print("Mean of PC:", mean_stat)

    cov_stat = calculate_covariance_matrix(lat_lon_matrix)
    print("Covariance of PC:", cov_stat)

    eigval_cov, eigvec_cov = np.linalg.eig(cov_stat)

    fig_20 = plt.figure(20)
    ax_20 = fig_20.add_subplot(111)

    ax_20.scatter(lat_lon_matrix[:, 0], lat_lon_matrix[:, 1], color='blue', label='Point Cloud')
    ax_20.scatter(mean_stat[0], mean_stat[1], color='red', label='Mean')

    # Plot the principal axes (eigenvectors)
    for i in range(2):
        eigenvec_rotated = eigvec_cov[:, i] / np.linalg.norm(eigvec_cov[:, i])
        eig_angle = np.arctan2(eigenvec_rotated[1], eigenvec_rotated[0])
        ax_20.arrow(mean_stat[0], mean_stat[1], 
                  np.sqrt(eigval_cov[i]) * np.cos(eig_angle), np.sqrt(eigval_cov[i]) * np.sin(eig_angle),
                  head_width=0.005, head_length=0.005, fc='k', ec='k')

    ax_20.set_xlabel('Latitude (deg)')
    ax_20.set_ylabel('Longitude (deg)')
    ax_20.set_title('Lat-Lon confidence plot')
    ax_20.grid(True)

    confidence_ellipse(cov_stat, mean_stat, ax_20, n_std=3, label=r'$3\sigma$', edgecolor='firebrick')
    confidence_ellipse(cov_stat, mean_stat, ax_20, n_std=2, label=r'$2\sigma$', edgecolor='fuchsia', linestyle='--')
    confidence_ellipse(cov_stat, mean_stat, ax_20, n_std=1, label=r'$1\sigma$', edgecolor='green', linestyle=':')
    
    ax_20.legend()
    fig_20.savefig("Lat_Lon_confidence_plot.jpg")
    # ax_20.show() 

def confidence_ellipse(cov, mean, ax, n_std=3.0, facecolor='none', **kwargs):
    """
    Create a plot of the covariance confidence ellipse from mean and covariance.

    Parameters
    ----------
    cov : matrix
    
    mean : vector

    ax : matplotlib.axes.Axes
        The Axes object to draw the ellipse into.

    n_std : float
        The number of standard deviations to determine the ellipse's radiuses.

    **kwargs
        Forwarded to `~matplotlib.patches.Ellipse`

    Returns
    -------
    matplotlib.patches.Ellipse
    """
    pearson = cov[0, 1]/np.sqrt(cov[0, 0] * cov[1, 1])
    # Using a special case to obtain the eigenvalues of this
    # two-dimensional dataset.
    ell_radius_x = np.sqrt(1 + pearson)
    ell_radius_y = np.sqrt(1 - pearson)
    ellipse = Ellipse((0, 0), width=ell_radius_x * 2, height=ell_radius_y * 2,
                      facecolor=facecolor, **kwargs)

    # Calculating the standard deviation of x from
    # the squareroot of the variance and multiplying
    # with the given number of standard deviations.
    scale_x = np.sqrt(cov[0, 0]) * n_std
    mean_x = mean[0]

    # calculating the standard deviation of y ...
    scale_y = np.sqrt(cov[1, 1]) * n_std
    mean_y = mean[1]

    transf = transforms.Affine2D() \
        .rotate_deg(45) \
        .scale(scale_x, scale_y) \
        .translate(mean_x, mean_y)

    ellipse.set_transform(transf + ax.transData)
    return ax.add_patch(ellipse)


def AMC_Driver(param):
    
    # plt.close('all')
    # Input parameters set
    np.set_printoptions(threshold=np.inf)


    rand_particle = random.randint(1, param['Initial_Ensamble_size'])

    Initial_Ensamble_size = param['Initial_Ensamble_size']
    AMC_Parameters = param['AMC_Parameters']
    cores = param['cores']

    # Propagation time: units seconds
    time_vector = param['time_vector']
    time_vector_len = param['time_vector_len']
    Final_Time = param['Final_Time']
    # Initial uncertainty: situational
    Phase_Space_Inputs = param['Phase_Space_Inputs']
    QoI_Func = param['QoI_Func']

    # Set propagator object and inputs
    # Propagator_Object = param['Propagator_Object']
    Propagator_Inputs = param['Propagator_Inputs']
    Plot_First_Particle = param['Plot_First_Particle']

    # Generate initial ensemble
    print('Generating initial Ensemble')

    # Generate uniform distributed particles by Latin-Hypercube Sampling
    a_low = np.zeros(AMC_Parameters['N'] + AMC_Parameters['Dim_Noise'])
    b_low = np.ones(AMC_Parameters['N'] + AMC_Parameters['Dim_Noise'])
    Initial_Sample = lhsu(a_low, b_low, Initial_Ensamble_size)


    Discrepency_object = total_discrepancy_compute(Initial_Sample)


    Initial_Ensamble_With_Noise_Draws = Phase_Space_Map(Initial_Sample,
                    Phase_Space_Inputs['Distribution_Type'],
                    Phase_Space_Inputs['Distribution_Parameters'])
    
    
    # ------------------------------------------------------------- #

    Initial_Ensamble = Initial_Ensamble_With_Noise_Draws[:, :AMC_Parameters['N']]

    np.savetxt('Initial_Ensamble.txt', Initial_Ensamble, delimiter=',',fmt='%f')


    Initial_Noise_Draw = []
    if AMC_Parameters['Dim_Noise'] != 0:
        Initial_Noise_Draw = Initial_Ensamble_With_Noise_Draws[:, AMC_Parameters['N']:]

    Propagator_Inputs['Noise_Ensamble'] = Initial_Noise_Draw
    QoI = QoI_Func(Initial_Ensamble)
    Current_Accuracy = RMSBootstrapSTD(QoI, AMC_Parameters['Number_Resample_Bootstrap'])
    
    
    # Run parallel particle filtering
    Monte_Carlo_Sample = []

    First_Particle_Time_Series = []
    

    for time_index in range(time_vector_len):
        Monte_Carlo_Sample_curr = {}
        Monte_Carlo_Sample_curr['Discrep_vals'] = {}
        Monte_Carlo_Sample_curr['Initial_Sample'] = np.zeros_like(Initial_Ensamble)
        Monte_Carlo_Sample_curr['Initial_Ensamble'] = np.zeros_like(Initial_Ensamble)
        Monte_Carlo_Sample_curr['Propagated_Particles'] = np.zeros_like(Initial_Ensamble)
        Monte_Carlo_Sample_curr['Discrep_vals']['Discrepency'] = 0
        Monte_Carlo_Sample_curr['Discrep_vals']['Part_1'] = 0
        Monte_Carlo_Sample_curr['Discrep_vals']['Part_2'] = 0
        Monte_Carlo_Sample_curr['Accuracy'] = 0
        Monte_Carlo_Sample_curr['QoI'] = np.zeros((Initial_Ensamble.shape[0], 1))
        Monte_Carlo_Sample_curr['Old_Sam_U'] = np.full((cores, AMC_Parameters['N'] + AMC_Parameters['Dim_Noise']), np.nan)
        Monte_Carlo_Sample.append(Monte_Carlo_Sample_curr)

    Monte_Carlo_Sample[0]['Initial_Sample'] = Initial_Sample
    Monte_Carlo_Sample[0]['Initial_Ensamble'] = Initial_Ensamble
    Monte_Carlo_Sample[0]['Propagated_Particles'] = Initial_Ensamble
    Monte_Carlo_Sample[0]['Accuracy'] = Current_Accuracy
    Monte_Carlo_Sample[0]['Discrep_vals'] = Discrepency_object
    Monte_Carlo_Sample[0]['QoI'] = QoI
    Monte_Carlo_Sample[0]['Old_Sam_U'] = Initial_Sample

    Removed_Particles = {}
    # Initialize removed particles structure
    Removed_Particles['Propagated_Particles'] = []
    Removed_Particles['Initial_Particles'] = []
    Removed_Particles['Propagated_Time'] = []

    First_Particle_Time_Series = []
    First_Particle_X_Series = []
    First_Particle_Y_Series = []
    First_Particle_Z_Series = []
    First_Particle_tr_Series = []
    First_Particle_rad_Series = []
    
    First_Particle_VX_Series = []
    First_Particle_VY_Series = []
    First_Particle_VZ_Series = []
    First_Particle_Vmag_Series = []
    
    Particle_X_Series = []
    Particle_Y_Series = []
    Particle_Z_Series = []
    
    
    #--------------------------------------#

    First_X_Series = []
    First_Y_Series = []
    First_Z_Series = []
    First_tr_Series = []
    First_rad_Series = []
    time_index = []
    
    First_VX_Series = []
    First_VY_Series = []
    First_VZ_Series = []
    First_Vmag_Series = []
    
    First_X_Series = np.append(First_X_Series, Initial_Ensamble[0, 0])
    First_Y_Series = np.append(First_Y_Series, Initial_Ensamble[0, 1])
    First_Z_Series = np.append(First_Z_Series, Initial_Ensamble[0, 2])

    print("Initial_Ensamble[0, 0]---: ", Initial_Ensamble[0, 0])
    print("Particle_X_Series---: ", np.size(Particle_X_Series))
    print("Particle_Y_Series---: ", np.size(Particle_Y_Series))
    print("Particle_Z_Series---: ", np.size(Particle_Z_Series))
    print("time_index---: ", np.size(time_index))
    #--------------------------------------#
    
    total_lp_ep = 0
    
    Old_Sam_U_stored = Monte_Carlo_Sample[0]['Old_Sam_U']

    # Adaptive MC
    start_time_index = 0
    prev_index = start_time_index
    
    First_tr_Series = np.append(First_tr_Series, start_time_index)

        #---------------------------------------------------------------#
        #                                                               #
        #                          Main_Loop End                        #
        #                                                               #
        #---------------------------------------------------------------#

    for Current_time_index in range(start_time_index, time_vector_len):
        print("\n")
        print(f"Currently running {Current_time_index + 1}/{time_vector_len} time instance, {time_vector[Current_time_index]} current time")

        if Current_time_index == 0:
            # The very first loop does nothing other than run particle
            # addition to check bounds. It does not forward propagate
            # particles so the future time is same as initial
            Propagator_Inputs['Initial_Time'] = 0
            Propagator_Inputs['Final_Time'] = 0

        else:  # Forward Propagation    #Propagate particles forward to Current_time_index from previouss time index

            Propagator_Inputs['Initial_Time'] = time_vector[Current_time_index - 1]  # set up above

            # derived from the inital ensamble so it doesn't change unless we add particles
            Monte_Carlo_Sample[Current_time_index]['Discrep_vals'] = Monte_Carlo_Sample[Current_time_index - 1]['Discrep_vals']  

            Monte_Carlo_Sample[Current_time_index]['Initial_Ensamble'] = Monte_Carlo_Sample[Current_time_index - 1]['Initial_Ensamble']

            Monte_Carlo_Sample[Current_time_index]['Initial_Sample'] = Monte_Carlo_Sample[Current_time_index - 1]['Initial_Sample']

            Particles_To_Propagate = Monte_Carlo_Sample[Current_time_index - 1]['Propagated_Particles']

            Propagator_Inputs['Final_Time'] = time_vector[Current_time_index]
            
            Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'], _, First_particle_data, Propagated_Inputs = Propagate(Propagator_Inputs, Particles_To_Propagate, rand_particle)
                    
            Propagator_Inputs = Propagated_Inputs
            print('Current_time_index----------------:',Current_time_index)
            
            #----------------------------------------------------------------
            #----------------------------------------------------------------
            
            Particle_X_Series = np.append(Particle_X_Series, Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,0])
            Particle_Y_Series = np.append(Particle_Y_Series, Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,1])
            Particle_Z_Series = np.append(Particle_Z_Series, Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,2])
            dfdf = np.transpose(Current_time_index*np.ones(Initial_Ensamble_size))
            time_index = np.append(time_index, dfdf)
            
            Ensamble_array = np.array([time_index, Particle_X_Series, Particle_Y_Series, Particle_Z_Series])

            particle_count = 0
            for i in range(0, Initial_Ensamble_size):   
                # print('particle_count: ')
                cur_x = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][i,0]
                cur_y = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][i,1]
                cur_z = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][i,2]
                
                Ensamble_alt = np.linalg.norm([cur_x, cur_y, cur_z]) - 6378.1366
                # print('i: ', i)
                if (Ensamble_alt < 40):
                    particle_count = particle_count + 1

            print('particle_count: ', particle_count)    
            if (particle_count > Initial_Ensamble_size*0.1):
                    break
            
            # needed for spmd
            Monte_Carlo_Sample[Current_time_index]['Old_Sam_U'] = Old_Sam_U_stored

            # set first particle time series data
            if Plot_First_Particle:
                First_Particle_Time_Series.append(First_particle_data[0])
                
                First_Particle_X_Series = np.append(First_Particle_X_Series, First_particle_data[1][:, 0])
                First_Particle_Y_Series = np.append(First_Particle_Y_Series, First_particle_data[1][:, 1])
                First_Particle_Z_Series = np.append(First_Particle_Z_Series, First_particle_data[1][:, 2])
                
                rad_first = np.sqrt(First_particle_data[1][:, 0]**2 + First_particle_data[1][:, 1]**2 + First_particle_data[1][:, 2]**2) - 6378.1366
                First_Particle_rad_Series = np.append(First_Particle_rad_Series, rad_first)
            
                First_Particle_VX_Series = np.append(First_Particle_VX_Series, First_particle_data[1][:, 3])
                First_Particle_VY_Series = np.append(First_Particle_VY_Series, First_particle_data[1][:, 4])
                First_Particle_VZ_Series = np.append(First_Particle_VZ_Series, First_particle_data[1][:, 5])
                
                Vmag_first = np.sqrt(First_particle_data[1][:, 3]**2 + First_particle_data[1][:, 4]**2 + First_particle_data[1][:, 5]**2)
                First_Particle_Vmag_Series = np.append(First_Particle_Vmag_Series, Vmag_first)
                
                First_Particle_tr_Series = np.append(First_Particle_tr_Series, First_particle_data[0])
                # --------------------------------------#
    
                First_X_Series = np.append(First_X_Series, First_particle_data[1][-1, 0])
                First_Y_Series = np.append(First_Y_Series, First_particle_data[1][-1, 1])
                First_Z_Series = np.append(First_Z_Series, First_particle_data[1][-1, 2])
                First_tr_Series = np.append(First_tr_Series, First_particle_data[0][-1])
               
                #--------------------------------------#
        
        Monte_Carlo_Sample[Current_time_index]['QoI'] = QoI_Func(Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'])
        # --------------------------------------------- #
        # --------------------------------------------- #
        Monte_Carlo_Sample[Current_time_index]['Accuracy'] = RMSBootstrapSTD(
            Monte_Carlo_Sample[Current_time_index]['QoI'], AMC_Parameters['Number_Resample_Bootstrap'])
        # --------------------------------------------- #
        # --------------------------------------------- #
        Current_Accuracy = Monte_Carlo_Sample[Current_time_index]['Accuracy']*0.00000000001
       
        # --------------------------------------------- #
        # --------------------------------------------- #
        print('Current_Accuracy: ', Current_Accuracy)
        if (Current_Accuracy > AMC_Parameters['Accuracy_Upper_Bound']).any():
            print('Adding particles')
            out = Particle_Addition_Common(Current_time_index, time_vector, Monte_Carlo_Sample, Removed_Particles,
                                           Propagator_Inputs, QoI_Func, Phase_Space_Inputs, AMC_Parameters)
            # needed for spmd
            Old_Sam_U_stored = out['New_Sam_U']

        elif (Current_Accuracy < AMC_Parameters['Accuracy_Lower_Bound']).any():
            print('This should have never happened, entered particle removal section')
            # out = Particle_Removal(Monte_Carlo_Sample)

        else:  # When accuracy is not outside of bounds, modify nothing
            out = Monte_Carlo_Sample[Current_time_index]
            out['Propagator_Inputs'] = Propagator_Inputs

        # Set current parameters after pushing time forward and possibly adding/removing particles
        Monte_Carlo_Sample[Current_time_index]['Initial_Sample'] = out['Initial_Sample']
        Monte_Carlo_Sample[Current_time_index]['Initial_Ensamble'] = out['Initial_Ensamble']
        Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'] = out['Propagated_Particles']
        Monte_Carlo_Sample[Current_time_index]['Discrep_vals'] = out['Discrep_vals']
        Monte_Carlo_Sample[Current_time_index]['Accuracy'] = out['Accuracy']
        Monte_Carlo_Sample[Current_time_index]['QoI'] = out['QoI']
        Propagator_Inputs = out['Propagator_Inputs']

        # Assert that the sizes of every ensamble piece matches
        # match dimensions
        assert (AMC_Parameters['N'] + AMC_Parameters['Dim_Noise'] == Monte_Carlo_Sample[Current_time_index]['Initial_Sample'].shape[1])
        assert (AMC_Parameters['N'] == Monte_Carlo_Sample[Current_time_index]['Initial_Ensamble'].shape[1])
        assert (AMC_Parameters['N'] == Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'].shape[1])

        # match sizes
        assert (Monte_Carlo_Sample[Current_time_index]['Initial_Ensamble'].shape[0] == Monte_Carlo_Sample[Current_time_index]['Initial_Sample'].shape[0])
        assert (Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'].shape[0] == Monte_Carlo_Sample[Current_time_index]['Initial_Sample'].shape[0])
        assert (Monte_Carlo_Sample[Current_time_index]['QoI'].shape[0] == Monte_Carlo_Sample[Current_time_index]['Initial_Sample'].shape[0])



        prev_index = Current_time_index
        
        #---------------------------------------------------------------#
        #                                                               #
        #                          Main_Loop End                        #
        #                                                               #
        #---------------------------------------------------------------#

    print('Adaptive process finished')
    
    #-------------------------------------------------------------------------------------------------------------------#
    #-------------------------------------------------------------------------------------------------------------------#
    


    Final_Monte_Carlo = Monte_Carlo_Sample[time_vector_len - 1]

    # Plot Final Initial Sample
    # fig, ax = plt.subplots()
    fig4 = plt.figure(4)
    ax4 = fig4.add_subplot(111)
    Sample_x = Monte_Carlo_Sample[time_vector_len - 1]['Initial_Sample'][:, 0]
    Sample_y = Monte_Carlo_Sample[time_vector_len - 1]['Initial_Sample'][:, 1]
    ax4.scatter(Sample_x, Sample_y)
    ax4.set_title("Final Initial Sample Plot: " + str(Final_Monte_Carlo['Initial_Sample'].shape[0]))
    fig4.savefig("fig1_InitialSamples.png")
    
    
    
    # Plot Final Initial Ensamble after getting mapped to phase space
    # fig, ax = plt.subplots()
    fig5 = plt.figure(5)
    ax5 = fig5.add_subplot(111)
    Ensamble_x = Monte_Carlo_Sample[time_vector_len - 1]['Initial_Ensamble'][:, 0]
    Ensamble_y = Monte_Carlo_Sample[time_vector_len - 1]['Initial_Ensamble'][:, 1]
    # Ensamble_z = Monte_Carlo_Sample[time_vector_len - 1]['Initial_Ensamble'][:, 2]
    
    
    ax5.scatter(Ensamble_x, Ensamble_y)
    ax5.set_title("Final Initial Particle Ensamble Plot: " + str(Final_Monte_Carlo['Initial_Ensamble'].shape[0]))
    fig5.savefig("fig5_FinalSamples.png")
    #Plot_First_Particle =False
    
    

    #--- Ensamble_array save ---#
    # Ensamble_array
    Ensamble_array_t = np.transpose(Ensamble_array)
    np.savetxt('Ensamble_array.txt', Ensamble_array_t, delimiter=',',fmt='%f')

    # ------------------------- #
    
    if Plot_First_Particle:
  
        # print('First_particle_data', First_Particle_Y_Series)
        # fig, ax = plt.add_subplot(projection='3d')
        fig6 = plt.figure(6)
        ax6 = fig6.add_subplot(111, projection='3d')
        
        sphere_r = 6378
        sphere_u = np.linspace(0, 2 * np.pi, 100)
        sphere_v = np.linspace(0, np.pi, 100)
        sphere_x = sphere_r * np.outer(np.cos(sphere_u), np.sin(sphere_v))
        sphere_y = sphere_r * np.outer(np.sin(sphere_u), np.sin(sphere_v))
        sphere_z = sphere_r * np.outer(np.ones(np.size(sphere_u)), np.cos(sphere_v))
        ax6.plot_surface(sphere_x, sphere_y, sphere_z, color='linen', alpha=0.5)
        
        ax6.plot(First_Particle_X_Series, First_Particle_Y_Series, First_Particle_Z_Series)
        
        array_xt = np.array([First_Particle_X_Series, First_Particle_Y_Series, First_Particle_Z_Series])
        array_x = np.transpose(array_xt)
        np.savetxt('pos.txt', array_x, delimiter=',',fmt='%f')
        
        array_vt = np.array([First_Particle_VX_Series, First_Particle_VY_Series, First_Particle_VZ_Series])
        array_v = np.transpose(array_vt)
        np.savetxt('vel.txt', array_v, delimiter=',',fmt='%f')
        
        #---------#
        array_pt = np.array([First_X_Series, First_Y_Series, First_Z_Series])
        array_p = np.transpose(array_pt)
        np.savetxt('pos_first.txt', array_p, delimiter=',',fmt='%f')
        
        array_tt = np.array([First_tr_Series])
        array_t = np.transpose(array_tt)
        np.savetxt('time_first.txt', array_t, delimiter=',',fmt='%f')
        
        
        ax6.set_aspect('equal', 'box')
        
        inip_x = AMC_Parameters['ini_x']
        inip_y = AMC_Parameters['ini_y']
        inip_z = AMC_Parameters['ini_z']
        ax6.plot(inip_x, inip_y, inip_z, 'go',)
        fig6.savefig("fig6_3D_plot.png")

        #---------#
        
        
        time_v = np.linspace(0, Final_Time, len(First_Particle_rad_Series))
        print("First_Particle_rad_Series_len", len(First_Particle_rad_Series))
        print("time_v_len", len(time_v))
        # First_Particle_rad_Series
        fig7 = plt.figure(7)
        ax7 = fig7.add_subplot(111)
        ax7.plot(First_Particle_rad_Series)
        ax7.set_xlabel('time instants')
        ax7.set_ylabel('Altitude (KM)')

        
        # First_Particle_rad_Series
        fig8 = plt.figure(8)
        ax8 = fig8.add_subplot(111)
        ax8.plot(First_Particle_rad_Series, First_Particle_Vmag_Series)
        ax8.set_ylabel('Velocity (KM/s)')
        ax8.set_xlabel('Altitude (KM)')
        
        fig9 = plt.figure(9)
        # ax9 = fig9.add_subplot(111)
        # ax9.plot(Particle_X_Series,'b.')
        # fig6 = plt.figure(6)
        ax9 = fig9.add_subplot(111, projection='3d')
        ax9.plot_surface(sphere_x, sphere_y, sphere_z, color='linen', alpha=0.5)     
        ax9.plot(Particle_X_Series, Particle_Y_Series, Particle_Z_Series,'b.')
        ax9.set_aspect('equal', 'box')
        ax9.plot(inip_x, inip_y, inip_z, 'go',)
        # fig9.savefig("fig6_3D_plot.png")
        
        
        #------------------------Final_Ensamble-------------------------#
        
        Final_Ensamble_x = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,0]
        Final_Ensamble_y = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,1]
        Final_Ensamble_z = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,2]
        
        Final_Ensamble_array_pt = np.array([Final_Ensamble_x, Final_Ensamble_y, Final_Ensamble_z])
        Final_Ensamble_array = np.transpose(Final_Ensamble_array_pt)
        np.savetxt('Final_Ensamble_array.txt', Final_Ensamble_array, delimiter=',',fmt='%f')
        
        print('Final_Ensamble_array[0,:]', Final_Ensamble_array[0,:])
        
        
        Final_velocity_x = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,3]
        Final_velocity_y = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,4]
        Final_velocity_z = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,5]
        Final_velocity_array_pt = np.array([Final_velocity_x, Final_velocity_y, Final_velocity_z])
        Final_velocity_array = np.transpose(Final_velocity_array_pt)
        
        #---------------------------------------------------------------#
        #                                                               #   
        #                         ECI to ECEF                           #
        #                                                               #
        #---------------------------------------------------------------#
        year = param['year']
        day = param['day']
        month = param['month']
        hours = param['hours']
        minutes = param['minutes']
        seconds = param['seconds']
        
        aeci = np.array([0, 0, 1])  # Replace with actual ECI acceleration vector
        jd, jdfrac = jday(year, month, day, hours, minutes, seconds)
        # print('---jd---: ', jd)
        ttt = (jd-2451545.0)/36525.0
        lod  =  0.0015563;  # Excess length of day in seconds
        xp   = -0.140682 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
        yp   =  0.333309 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
        eqeterms = 2  # Terms for ast calculation
        # ddpsi = 0.0001  # Delta psi correction to GCRF in radians
        # ddeps = 0.0001  # Delta eps correction to GCRF in radians

        conv = const.pi / (180.0*3600.0)
        ddpsi = -0.052195 * conv; #" to rad
        ddeps = -0.003875 * conv

        r_ecef_x = []
        r_ecef_y = []
        r_ecef_z = []
        
        v_ecef_x = []
        v_ecef_y = []
        v_ecef_z = []

        for i in range(0, len(array_v), 1):
            # print('Final_Ensamble_array[i,:]', Final_Ensamble_array[i,:])
            reci = np.array([array_x[i,0], array_x[i,1], array_x[i,2]])
            veci = np.array([array_v[i,0], array_v[i,1], array_v[i,2]])
            recef, vecef, aecef = eci_2_ecef(reci, veci, aeci, ttt, jd, lod, xp, yp, eqeterms, ddpsi, ddeps)
            
            r_ecef_x = np.append(r_ecef_x, recef[0])
            r_ecef_y = np.append(r_ecef_y, recef[1])
            r_ecef_z = np.append(r_ecef_z, recef[2])
            
            v_ecef_x = np.append(v_ecef_x, vecef[0])
            v_ecef_y = np.append(v_ecef_y, vecef[1])
            v_ecef_z = np.append(v_ecef_z, vecef[2])
        
        r_ecef_array_pt = np.array([r_ecef_x, r_ecef_y, r_ecef_z])
        r_ecef_array = np.transpose(r_ecef_array_pt)


        dt_time = str(datetime.now())
        np.savetxt(str(dt_time[0:4]) + '_' + str(dt_time[5:7]) + '_'  + str(dt_time[8:10]) + '_'\
                   + str(dt_time[11:13]) + '_' + str(dt_time[14:16]) + '_' + str(dt_time[17:19])\
                       + '.' + str(dt_time[20:26]) +  '.txt', r_ecef_array, delimiter=',',fmt='%f')
        # np.savetxt('r_ecef.txt', r_ecef_array, delimiter=',',fmt='%f')
        
        
        # print('r_ecef', r_ecef_array)
        plot_lat_lon_confidence(r_ecef_array)
        
        
        
        #---------------------------------------------------------------#
        #                                                               #   
        #                                                               #
        #                                                               #
        #---------------------------------------------------------------#
        
       
    # print('np.shape(Particle_X_Series', np.shape(Particle_X_Series))
    print('numrows = ', len(Particle_X_Series))    # 3 rows in your example
    
    print('\n')
    print('\n')
    print('total_loop_ep: ', total_lp_ep)

