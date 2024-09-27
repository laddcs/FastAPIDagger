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
# from Python_Translation_orbital.prop_new import Propagate
from datetime import datetime
from Python_Translation_orbital.coe2rv import coe2rv

import h5py
import os
import json
import seaborn as sns
sns.set_theme(style="dark")
import scipy.stats as stats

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
from Python_Translation_orbital.Plot_data import plot_lat_lon_confidence

# funcptr = rhs.address
#--------------------------------------------------------------------------------#
# def plot_lat_lon_confidence(ecef_coords_km):
#     # ecef_coords_km = np.loadtxt(file_path, delimiter=',')
#     geodetic_coords_km = ecef_to_geodetic(ecef_coords_km)

#     # Extract the first two columns (latitude and longitude)
#     lat_lon_matrix = geodetic_coords_km[:, :2]

#     np.savetxt('lat_lon_matrix.txt', lat_lon_matrix, delimiter=',',fmt='%f')

#     mean_stat = calculate_centroid(lat_lon_matrix)
#     print("Mean of PC:", mean_stat)

#     cov_stat = calculate_covariance_matrix(lat_lon_matrix)
#     print("Covariance of PC:", cov_stat)

#     eigval_cov, eigvec_cov = np.linalg.eig(cov_stat)

#     fig_20 = plt.figure(20)
#     ax_20 = fig_20.add_subplot(111)

#     ax_20.scatter(lat_lon_matrix[:, 0], lat_lon_matrix[:, 1], color='blue', label='Point Cloud')
#     ax_20.scatter(mean_stat[0], mean_stat[1], color='red', label='Mean')

#     # Plot the principal axes (eigenvectors)
#     for i in range(2):
#         eigenvec_rotated = eigvec_cov[:, i] / np.linalg.norm(eigvec_cov[:, i])
#         eig_angle = np.arctan2(eigenvec_rotated[1], eigenvec_rotated[0])
#         ax_20.arrow(mean_stat[0], mean_stat[1], 
#                   np.sqrt(eigval_cov[i]) * np.cos(eig_angle), np.sqrt(eigval_cov[i]) * np.sin(eig_angle),
#                   head_width=0.005, head_length=0.005, fc='k', ec='k')

#     ax_20.set_xlabel('Latitude (deg)')
#     ax_20.set_ylabel('Longitude (deg)')
#     ax_20.set_title('Lat-Lon confidence plot')
#     ax_20.grid(True)

#     confidence_ellipse(cov_stat, mean_stat, ax_20, n_std=3, label=r'$3\sigma$', edgecolor='firebrick')
#     confidence_ellipse(cov_stat, mean_stat, ax_20, n_std=2, label=r'$2\sigma$', edgecolor='fuchsia', linestyle='--')
#     confidence_ellipse(cov_stat, mean_stat, ax_20, n_std=1, label=r'$1\sigma$', edgecolor='green', linestyle=':')
    
#     ax_20.legend()
#     fig_20.savefig("Lat_Lon_confidence_plot.jpg")
#     # ax_20.show() 

# def confidence_ellipse(cov, mean, ax, n_std=3.0, facecolor='none', **kwargs):
#     """
#     Create a plot of the covariance confidence ellipse from mean and covariance.

#     Parameters
#     ----------
#     cov : matrix
    
#     mean : vector

#     ax : matplotlib.axes.Axes
#         The Axes object to draw the ellipse into.

#     n_std : float
#         The number of standard deviations to determine the ellipse's radiuses.

#     **kwargs
#         Forwarded to `~matplotlib.patches.Ellipse`

#     Returns
#     -------
#     matplotlib.patches.Ellipse
#     """
#     pearson = cov[0, 1]/np.sqrt(cov[0, 0] * cov[1, 1])
#     # Using a special case to obtain the eigenvalues of this
#     # two-dimensional dataset.
#     ell_radius_x = np.sqrt(1 + pearson)
#     ell_radius_y = np.sqrt(1 - pearson)
#     ellipse = Ellipse((0, 0), width=ell_radius_x * 2, height=ell_radius_y * 2,
#                       facecolor=facecolor, **kwargs)

#     # Calculating the standard deviation of x from
#     # the squareroot of the variance and multiplying
#     # with the given number of standard deviations.
#     scale_x = np.sqrt(cov[0, 0]) * n_std
#     mean_x = mean[0]

#     # calculating the standard deviation of y ...
#     scale_y = np.sqrt(cov[1, 1]) * n_std
#     mean_y = mean[1]

#     transf = transforms.Affine2D() \
#         .rotate_deg(45) \
#         .scale(scale_x, scale_y) \
#         .translate(mean_x, mean_y)

#     ellipse.set_transform(transf + ax.transData)
#     return ax.add_patch(ellipse)

# ------------------------------------------------------------------------ Sriram -----------------------------------------------------------------------


# def point_in_ellipse(x, y, cx, cy, semi_major, semi_minor, angle_rad, ellipse_bound=1):
#     x_trans = x - cx
#     y_trans = y - cy
#     angle_rad = np.arctan2(semi_minor * y_trans, semi_major * x_trans)
#     x_proj = x_trans * np.cos(angle_rad) + y_trans * np.sin(angle_rad)
#     y_proj = x_trans * np.sin(angle_rad) - y_trans * np.cos(angle_rad)    
#     distance = (x_proj / semi_major) ** 2 + (y_proj / semi_minor) ** 2
#     return distance <= ellipse_bound

# def degrees_to_km_latitude(lat_deg):
#     return lat_deg * 110.574 #km

# def degrees_to_km_longitude(lon_deg, lat_deg):
#     return lon_deg * (111.320 * np.cos(np.radians(lat_deg))) #km

# def convert_to_serializable(obj):
#     if isinstance(obj, np.ndarray):
#         return {
#             'data': obj.tolist(),
#             'shape': obj.shape
#         }
#     raise TypeError("Type not serializable")

# def confidence_ellipse(cov, mean, ax, chisq, facecolor='none', **kwargs):
#     """
#     Create a plot of the covariance confidence ellipse from mean and covariance.
#     """
#     pearson = cov[0, 1]/np.sqrt(cov[0, 0] * cov[1, 1])
#     # Avoiding eigenval calc by using pearson coefficient
#     ell_radius_x = np.sqrt(1 + pearson)
#     ell_radius_y = np.sqrt(1 - pearson)
#     ellipse = Ellipse((0, 0), width=ell_radius_x * 2, height=ell_radius_y * 2,
#                       facecolor=facecolor, **kwargs)

#     scale_x = np.sqrt(cov[0, 0] * chisq)
#     mean_x = mean[0]

#     scale_y = np.sqrt(cov[1, 1] * chisq)
#     mean_y = mean[1]

#     transf = transforms.Affine2D() \
#         .rotate_deg(45) \
#         .scale(scale_x, scale_y) \
#         .translate(mean_x, mean_y)

#     ellipse.set_transform(transf + ax.transData)
    
#     semi_x = ell_radius_x * scale_x    
#     semi_y = ell_radius_y * scale_y
    
#     if semi_x > semi_y:
#         semi_major = semi_x
#         semi_minor = semi_y
#     else:
#         semi_major = semi_y
#         semi_minor = semi_x
    
#     ax.add_patch(ellipse)   
#     prob = stats.chi2.cdf(chisq, df=2)
#     return semi_major, semi_minor, ellipse, prob







# def plot_lat_lon_confidence(ecef_coords_km, hist_flag=0, hist_bins=10):
#     save_attributes = {}
    
#     # Load data and transform
#     # ecef_coords_km = np.loadtxt(file_path, delimiter=',')
#     geodetic_coords_km = ecef_to_geodetic(ecef_coords_km)
#     save_attributes['PointCloudCartesian(ECEF)'] = ecef_coords_km
    
#     lat_lon_matrix = geodetic_coords_km[:, :2]
#     save_attributes['PointCloudLatLon'] = lat_lon_matrix
#     altitude = geodetic_coords_km[:, 2]
#     save_attributes['PointCloudAltitude'] = altitude

#     # Calculate statistics
#     centroid = calculate_centroid(lat_lon_matrix)
#     save_attributes['Centroid'] = centroid
#     print("Centroid of Point Cloud:", centroid)
#     covariance_matrix = calculate_covariance_matrix(lat_lon_matrix)
#     save_attributes['CovarianceMatrix'] = covariance_matrix
#     print("Covariance Matrix of Point Cloud:", covariance_matrix)

#     eigenvalues, eigenvectors = np.linalg.eig(covariance_matrix)
#     save_attributes['Eigenvalues'] = eigenvalues
#     save_attributes['Eigenvectors'] = eigenvectors

#     # Plotting section
#     fig, ax = plt.subplots()
#     figManager = plt.get_current_fig_manager()
#     # figManager.window.showMaximized()
    
#     if hist_flag:
#         hist = sns.histplot(x=lat_lon_matrix[:, 0], y=lat_lon_matrix[:, 1], bins=hist_bins, pthresh=.1, 
#                      cmap=sns.light_palette("darkblue", as_cmap=True), stat="percent", 
#                      cbar=True, cbar_kws=dict(shrink=.75, label='Percent'))
#         cbar = hist.collections[0].colorbar
#         cbar.set_label('Percent', fontweight='bold')
#         cbar.ax.yaxis.set_tick_params(labelsize=10)
#         cbar.ax.set_yticklabels(cbar.ax.get_yticklabels(), fontweight='bold')
    
#     sns.scatterplot(x=lat_lon_matrix[:, 0], y=lat_lon_matrix[:, 1], s=20, color=".15", label='Point Cloud')
        
#     for i in range(2):
#         eigenvec_rotated = eigenvectors[:, i] 
#         eig_angle = np.arctan2(eigenvec_rotated[1], eigenvec_rotated[0])
#         ax.arrow(centroid[0], centroid[1], 
#                  np.sqrt(eigenvalues[i]) * np.cos(eig_angle), np.sqrt(eigenvalues[i]) * np.sin(eig_angle),
#                  head_width=0.005, head_length=0.005, fc='k', ec='k')

#     plt.xlabel('Latitude (deg)', fontweight='bold')
#     plt.ylabel('Longitude (deg)', fontweight='bold')
#     plt.title('Lat-Lon Confidence Plot', fontweight='bold')
#     plt.grid(True)
#     # fig.savefig("Lat_Lon_confidence_plot.jpg")

#     confidence_levels = [0.60, 0.80, 0.90, 0.95, 0.99]
#     colors = ['darkblue', 'mediumblue', 'blue', 'royalblue', 'dodgerblue']
#     alphas = [0.3, 0.25, 0.2, 0.15, 0.1]
#     ellipses = []
    
#     for confidence, color, alpha in zip(confidence_levels, colors, alphas):
#         semi_major, semi_minor, ellipse, probability = confidence_ellipse(
#             covariance_matrix, centroid, ax, chisq=stats.chi2.ppf(confidence, df=2), 
#             facecolor=color, edgecolor=color, alpha=alpha
#         )
#         ellipses.append(ellipse)
#         save_attributes[f'{int(confidence*100)}%_Ellipse_Axis(Major,Minor)(deg)'] = [semi_major, semi_minor]
#         # save_attributes[f'{int(confidence*100)}%_Probability'] = probability
    
#     ax.scatter(centroid[0], centroid[1], color='red', label='Centroid')
#     handles, labels = ax.get_legend_handles_labels()
#     handles.extend(ellipses)
#     labels.extend([f'{int(conf*100)}%' for conf in confidence_levels])
#     ax.legend(handles, labels, prop={'weight':'bold'})

#     # Save section
#     # plt.savefig(fig_path + r'.pdf')
#     # plt.savefig(fig_path + r'.png')
#     plt.savefig("Lat_Lon_confidence_plot_new.jpg")
    
#     for confidence in confidence_levels:
#         semi_major, semi_minor = save_attributes[f'{int(confidence*100)}%_Ellipse_Axis(Major,Minor)(deg)']
#         save_attributes[f'{int(confidence*100)}%_Ellipse_Axis(Major,Minor)(km)'] = [
#             degrees_to_km_longitude(semi_major, semi_minor), degrees_to_km_latitude(semi_minor)
#         ]
    
#     # Save attributes to JSON
#     plt_attributes_file = 'AMC_plot_data.json'
#     with open(plt_attributes_file, 'w') as json_file:
#         json.dump(save_attributes, json_file, default=convert_to_serializable, indent=4)
                       
#     plt.show()

# def plot_lat_lon_confidence(ecef_coords_km, hist_flag=0, hist_bins=10):
#     save_attributes = {}
   
#     # Load data and transform
#     # ecef_coords_km = np.loadtxt(file_path, delimiter=',')
#     geodetic_coords_km = ecef_to_geodetic(ecef_coords_km)
#     save_attributes['PointCloudCartesian(ECEF)'] = ecef_coords_km
   
#     lat_lon_matrix = geodetic_coords_km[:, :2]
#     lon_lat_matrix = lat_lon_matrix[:, [1, 0]]
#     save_attributes['PointCloudLatLon'] = lon_lat_matrix
#     altitude = geodetic_coords_km[:, 2]
#     save_attributes['PointCloudAltitude'] = altitude
 
#     # Calculate statistics
#     centroid = calculate_centroid(lon_lat_matrix)
#     save_attributes['Centroid'] = centroid
#     print("Centroid of Point Cloud:", centroid)
#     covariance_matrix = calculate_covariance_matrix(lon_lat_matrix)
#     save_attributes['CovarianceMatrix'] = covariance_matrix
#     print("Covariance Matrix of Point Cloud:", covariance_matrix)
 
#     eigenvalues, eigenvectors = np.linalg.eig(covariance_matrix)
#     save_attributes['Eigenvalues'] = eigenvalues
#     save_attributes['Eigenvectors'] = eigenvectors

#     np.savetxt('lat_lon_matrix.txt', lat_lon_matrix, delimiter=',',fmt='%f')

#     np.savetxt('altitude.txt', altitude, delimiter=',',fmt='%f')
 
#     # Plotting section
#     fig, ax = plt.subplots()
#     figManager = plt.get_current_fig_manager()
#     # figManager.window.showMaximized()
   
#     # sns.scatterplot(x=lon_lat_matrix[:, 0], y=lon_lat_matrix[:, 1], s=20, color=".15", label='Point Cloud')
       
#     if hist_flag:
#         hist = sns.histplot(x=lon_lat_matrix[:, 0], y=lon_lat_matrix[:, 1], bins=hist_bins, pthresh=.1,
#                      cmap=sns.light_palette("blue", as_cmap=True), stat="percent",
#                      cbar=True, cbar_kws=dict(shrink=.75, label='Percent'), alpha=0.7)
#         cbar = hist.collections[0].colorbar
#         cbar.set_label('Percent', fontweight='bold')
#         cbar.ax.yaxis.set_tick_params(labelsize=10)
#         cbar.ax.set_yticklabels(cbar.ax.get_yticklabels(), fontweight='bold')
   
#     sns.scatterplot(x=lon_lat_matrix[:, 0], y=lon_lat_matrix[:, 1], s=10, color="0.05", label='Point Cloud')
       
#     for i in range(2):
#         eigenvec_rotated = eigenvectors[:, i]
#         eig_angle = np.arctan2(eigenvec_rotated[1], eigenvec_rotated[0])
#         ax.arrow(centroid[0], centroid[1],
#                  np.sqrt(eigenvalues[i]) * np.cos(eig_angle), np.sqrt(eigenvalues[i]) * np.sin(eig_angle),
#                  head_width=0.005, head_length=0.005, fc='k', ec='k')
 
#     plt.ylabel('Latitude (deg)', fontweight='bold')
#     plt.xlabel('Longitude (deg)', fontweight='bold')
#     plt.title('Lat-Lon Confidence Plot', fontweight='bold')
#     plt.grid(True)
 
#     confidence_levels = [0.99, 0.95, 0.90, 0.80, 0.60]
#     colors = ['dodgerblue', 'royalblue', 'blue', 'mediumblue', 'darkblue']
#     alphas = [0.2, 0.15, 0.2, 0.25, 0.3]
 
#     ellipses = []
   
#     for confidence, color, alpha in zip(confidence_levels, colors, alphas):
#         semi_major, semi_minor, ellipse, probability = confidence_ellipse(
#             covariance_matrix, centroid, ax, chisq=stats.chi2.ppf(confidence, df=2),
#             facecolor=(color, alpha), edgecolor='black', alpha=None, linewidth=1
#         )
#         ellipses.append(ellipse)
#         save_attributes[f'{int(confidence*100)}%_Ellipse_Axis(Major,Minor)(deg)'] = [semi_major, semi_minor]
#         # save_attributes[f'{int(confidence*100)}%_Probability'] = probability
   
#     ax.scatter(centroid[0], centroid[1], color='red', label='Centroid')
#     handles, labels = ax.get_legend_handles_labels()
#     handles.extend(ellipses)
#     labels.extend([f'{int(conf*100)}%' for conf in confidence_levels])
#     ax.legend(handles, labels, prop={'weight':'bold'})
 
#     # Save section
#     # plt.savefig(fig_path + r'.pdf')
#     # plt.savefig(fig_path + r'.png')
#     plt.savefig("Lat_Lon_confidence_plot_new.png")
#     for confidence in confidence_levels:
#         semi_major, semi_minor = save_attributes[f'{int(confidence*100)}%_Ellipse_Axis(Major,Minor)(deg)']
#         save_attributes[f'{int(confidence*100)}%_Ellipse_Axis(Major,Minor)(km)'] = [
#             degrees_to_km_longitude(semi_major, semi_minor), degrees_to_km_latitude(semi_minor)
#         ]
   
#     # Save attributes to JSON
#     plt_attributes_file = 'AMC_plot_data.json'
#     with open(plt_attributes_file, 'w') as json_file:
#         json.dump(save_attributes, json_file, default=convert_to_serializable, indent=4)
                       
#     plt.show()


#----------------------------------------------------------------------------------#
#----------------------------------------------------------------------------------#
#----------------------------------------------------------------------------------#

def AMC_Core_Routine(param):
    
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

    # a_lowkp = np.zeros(AMC_Parameters['N'] + AMC_Parameters['Dim_Noise']+1)
    # b_lowkp = np.ones(AMC_Parameters['N'] + AMC_Parameters['Dim_Noise']+1)
    # Initial_Samplekp = lhsu(a_lowkp, b_lowkp, Initial_Ensamble_size)

    # IEWND_kp = Phase_Space_Map(Initial_Samplekp,
    #                 Phase_Space_Inputs['Distribution_Type'],
    #                 Phase_Space_Inputs['Distribution_Parameterskp'])
    
    Initial_Ensamble_With_Noise_Draws = Phase_Space_Map(Initial_Sample,
                    Phase_Space_Inputs['Distribution_Type'],
                    Phase_Space_Inputs['Distribution_Parameters'])
    # print(IEWND)
    IEWND = []
    xr_ijk = []
    yr_ijk = []
    zr_ijk = []
    xv_ijk = []
    yv_ijk = []
    zv_ijk = []

# (p, ecc, incl, raan, argp, nu, arglat, truelon, lonper, mu)
    mu = 398600.4415    
    # for esi in range(0,Initial_Ensamble_size,1):
    #     r_ijk, v_ijk = coe2rv(IEWND_kp[esi,0], IEWND_kp[esi,1], IEWND_kp[esi,2],IEWND_kp[esi,3], IEWND_kp[esi,4], abs(IEWND_kp[esi,5]), IEWND_kp[esi,6], param['truelon'], param['lonper'], mu)

    #     xr_ijk = np.append(xr_ijk, r_ijk[0])
    #     yr_ijk = np.append(yr_ijk, r_ijk[1])
    #     zr_ijk = np.append(zr_ijk, r_ijk[2])

    #     xv_ijk = np.append(xv_ijk, v_ijk[0])
    #     yv_ijk = np.append(yv_ijk, v_ijk[1])
    #     zv_ijk = np.append(zv_ijk, v_ijk[2])

    #     # inter_val = np.append(r_ijk, v_ijk)
    #     # IEWND = np.append(IEWND, inter_val)

    # # Initial_Ensamble_With_Noise_Draws
    # int_IEWND = np.array([xr_ijk, yr_ijk, zr_ijk, xv_ijk, yv_ijk, zv_ijk])
    # IEWND = np.transpose(int_IEWND)

    # print(IEWND)
    # print("-----\n")
    # print(Initial_Ensamble_With_Noise_Draws)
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
    
    Particle_Series_index = []
    Particle_X_Series = []
    Particle_Y_Series = []
    Particle_Z_Series = []
    # Particle_Series_index = np.append(Particle_Series_index, Initial_Ensamble[:, 0])
    # Particle_X_Series = np.append(Particle_X_Series, Initial_Ensamble[:, 0])
    # Particle_Y_Series = np.append(Particle_Y_Series, Initial_Ensamble[:, 1])
    # Particle_Z_Series = np.append(Particle_Z_Series, Initial_Ensamble[:, 2])
   
    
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
    
    First_X_Series = np.append(First_X_Series, Initial_Ensamble[rand_particle, 0])
    First_Y_Series = np.append(First_Y_Series, Initial_Ensamble[rand_particle, 1])
    First_Z_Series = np.append(First_Z_Series, Initial_Ensamble[rand_particle, 2])

    print("Initial_Ensamble[0, 0]---: ", Initial_Ensamble[0, 0])
    # print("Particle_X_Series---: ", np.size(Particle_X_Series))
    # print("Particle_Y_Series---: ", np.size(Particle_Y_Series))
    # print("Particle_Z_Series---: ", np.size(Particle_Z_Series))
    # print("time_index---: ", np.size(time_index))
    #--------------------------------------#
    
    total_lp_ep = 0
    
    Old_Sam_U_stored = Monte_Carlo_Sample[0]['Old_Sam_U']

    # Adaptive MC
    start_time_index = 0
    prev_index = start_time_index
    
    First_tr_Series = np.append(First_tr_Series, start_time_index)

    year = param['year']
    day = param['day']
    month = param['month']
    hours = param['hours']
    minutes = param['minutes']
    seconds = param['seconds']

    B_C = param['BC']

    jd, jdfrac = jday(year, month, day, hours, minutes, seconds)
    print('jd, jdfrac', jd + jdfrac)
    jd1 = []
    # jd1 = jd + jdfrac
    jd1 = np.append(jd1, jd + jdfrac)
    jd0 = jd + jdfrac
    print('jd0---------------------------', jd0)
        #---------------------------------------------------------------#
        #                                                               #
        #                        Main_Loop_Begin                        #
        #                                                               #
        #---------------------------------------------------------------#

    for Current_time_index in range(start_time_index, time_vector_len):
        print("\n")
        # print(f"Currently running {Current_time_index + 1}/{time_vector_len} time instance, {time_vector[Current_time_index]} current time")

        if Current_time_index > 0:
            jd1 = np.append(jd1,jd0 + time_vector[Current_time_index-1]/86400.0)

        print('jd1---------------------------', jd1[Current_time_index])
        if Current_time_index == 0:
            print(f"Currently running {Current_time_index + 1}/{time_vector_len} time instance, {time_vector[Current_time_index]} current time")
            # The very first loop does nothing other than run particle
            # addition to check bounds. It does not forward propagate
            # particles so the future time is same as initial
            Propagator_Inputs['Initial_Time'] = 0
            Propagator_Inputs['Final_Time'] = 0

            # dfd0 = np.transpose(0*np.ones(Initial_Ensamble_size))
            # time_index = np.append(time_index, dfd0)
            # Ensamble_array = np.array([time_index, Particle_X_Series, Particle_Y_Series, Particle_Z_Series])


        else:  # Forward Propagation    #Propagate particles forward to Current_time_index from previouss time index
            print(f"Currently running {Current_time_index + 1}/{time_vector_len} time instance, {time_vector[Current_time_index-1]} current time")
            Propagator_Inputs['Initial_Time'] = time_vector[Current_time_index - 1]  # set up above

            # derived from the inital ensamble so it doesn't change unless we add particles
            Monte_Carlo_Sample[Current_time_index]['Discrep_vals'] = Monte_Carlo_Sample[Current_time_index - 1]['Discrep_vals']  
            # --------------------------------------------- #
            Monte_Carlo_Sample[Current_time_index]['Initial_Ensamble'] = Monte_Carlo_Sample[Current_time_index - 1]['Initial_Ensamble']
            # --------------------------------------------- #
            Monte_Carlo_Sample[Current_time_index]['Initial_Sample'] = Monte_Carlo_Sample[Current_time_index - 1]['Initial_Sample']
            # --------------------------------------------- #
            Particles_To_Propagate = Monte_Carlo_Sample[Current_time_index - 1]['Propagated_Particles']
            # --------------------------------------------- #
            Propagator_Inputs['Final_Time'] = time_vector[Current_time_index]
            # --------------------------------------------- #            
            Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'], _, First_particle_data, Final_Particle_time_Data, Propagated_Inputs, Propagated_Particles_array = Propagate(Propagator_Inputs, Particles_To_Propagate, rand_particle, jd1[Current_time_index], B_C)
                    
            Propagator_Inputs = Propagated_Inputs
            print('Current_time_index----------------:',Current_time_index)
            
            #----------------------------------------------------------------
            #----------------------------------------------------------------
            # Particle_Series_index = np.append(Particle_Series_index, Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,0])
            # Particle_X_Series = np.append(Particle_X_Series, Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,1])
            # Particle_Y_Series = np.append(Particle_Y_Series, Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,2])
            # Particle_Z_Series = np.append(Particle_Z_Series, Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][:,3])

            Particle_Series_index = np.append(Particle_Series_index, Propagated_Particles_array[:,0])
            Particle_X_Series = np.append(Particle_X_Series, Propagated_Particles_array[:,1])
            Particle_Y_Series = np.append(Particle_Y_Series, Propagated_Particles_array[:,2])
            Particle_Z_Series = np.append(Particle_Z_Series, Propagated_Particles_array[:,3])

            print('len(Propagated_Particles_array[:,0])----------------:',len(Propagated_Particles_array[:,0]))

            dfdf = np.transpose(Current_time_index*np.ones(len(Propagated_Particles_array[:,0])))
            time_index = np.append(time_index, dfdf)

            print('time_index----------------:',len(time_index))
            
            Ensamble_array = np.array([time_index, Particle_Series_index, Particle_X_Series, Particle_Y_Series, Particle_Z_Series])

            particle_count = 0

            
            
            #-------------------------------------------------------------------------------------#

            # needed for spmd
            Monte_Carlo_Sample[Current_time_index]['Old_Sam_U'] = Old_Sam_U_stored

            #-------------------------------------------------------------------------------------#
            # set first particle time series data
            if Plot_First_Particle:
                First_Particle_Time_Series.append(First_particle_data[0])
                
                print("First_particle_data: ", len(First_particle_data))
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
               
                #-------------------------------------------------------------------------------------#
            

            #-----Loop to check if particles have crossed some altitude to declare as landed------
            for i in range(0, Initial_Ensamble_size):   
                # print('particle_count: ')
                cur_x = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][i,0]
                cur_y = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][i,1]
                cur_z = Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'][i,2]
                
                Ensamble_alt = np.linalg.norm([cur_x, cur_y, cur_z]) - 6378.1366
                # print('i: ', i)
                if (Ensamble_alt < 1):
                    particle_count = particle_count + 1

            print('particle_count: ', particle_count)    
            if (particle_count > Initial_Ensamble_size*0.3):
                    break
        
        Monte_Carlo_Sample[Current_time_index]['QoI'] = QoI_Func(Monte_Carlo_Sample[Current_time_index]['Propagated_Particles'])
        # --------------------------------------------- #
        # --------------------------------------------- #
        Monte_Carlo_Sample[Current_time_index]['Accuracy'] = RMSBootstrapSTD(Monte_Carlo_Sample[Current_time_index]['QoI'], AMC_Parameters['Number_Resample_Bootstrap'])
        # --------------------------------------------- #
        # --------------------------------------------- #
        Current_Accuracy = Monte_Carlo_Sample[Current_time_index]['Accuracy']*0.00000000001
        # --------------------------------------------- #
        # --------------------------------------------- #
        print('Current_Accuracy: ', Current_Accuracy)
        if (Current_Accuracy > AMC_Parameters['Accuracy_Upper_Bound']).any():
            print('Adding particles')
            out = Particle_Addition_Common(Current_time_index, time_vector, Monte_Carlo_Sample, Removed_Particles, Propagator_Inputs, QoI_Func, Phase_Space_Inputs, AMC_Parameters)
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
        # # match dimensions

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
        #                          Main_Loop_End                        #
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
    
    

    #--- Ensamble_array save ---#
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

        array_f_t = np.array([First_Particle_tr_Series])
        array_ft = np.transpose(array_f_t)
        np.savetxt('time.txt', array_ft, delimiter=',',fmt='%f')
        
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
        np.savetxt('Final_velocity_array.txt', Final_velocity_array, delimiter=',',fmt='%f')
        #---------------------------------------------------------------#
        #                                                               #   
        #                         ECI to ECEF                           #
        #                                                               #
        #---------------------------------------------------------------#

        #-----------------------For First Particle----------------------#
        print('len_jd1', len(jd1), len(array_x))
        
        aeci = np.array([0, 0, 1]) 
        jd = jd1[-1]
        ttt = (jd-2451545.0)/36525.0
        lod  =  0.0015563;  # Excess length of day in seconds
        # xp   = -0.140682 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds
        # yp   =  0.333309 * (const.pi / (180.0*3600.0))  # Polar motion coefficient in arc seconds

        xp = 4.982575644867034e-07
        yp = 1.213207451882125e-06
        eqeterms = 2  # Terms for ast calculation

        conv = const.pi / (180.0*3600.0)
        ddpsi = -0.052195 * conv; #" to rad
        ddeps = -0.003875 * conv

        r_ecef_x = []
        r_ecef_y = []
        r_ecef_z = []
        
        v_ecef_x = []
        v_ecef_y = []
        v_ecef_z = []

        r_ecef_xf = []
        r_ecef_yf = []
        r_ecef_zf = []
        
        v_ecef_xf = []
        v_ecef_yf = []
        v_ecef_zf = []

        for i in range(0, len(array_x), 1):
            # print('Final_Ensamble_array[i,:]', Final_Ensamble_array[i,:])
            reci = np.array([array_x[i,0], array_x[i,1], array_x[i,2]])
            veci = np.array([array_v[i,0], array_v[i,1], array_v[i,2]])

            jd = jd1[-1]
            # print('---jd---: ', i)
            # if (i < 150):
                # print('---jd---: ', i,"---", array_ft[i], "---", array_x[i])
            ttt = (jd-2451545.0)/36525.0

            recef, vecef = eci_2_ecef(reci, veci, ttt, jd, lod, xp, yp, eqeterms, ddpsi, ddeps)
            
            r_ecef_x = np.append(r_ecef_x, recef[0])
            r_ecef_y = np.append(r_ecef_y, recef[1])
            r_ecef_z = np.append(r_ecef_z, recef[2])
            
            v_ecef_x = np.append(v_ecef_x, vecef[0])
            v_ecef_y = np.append(v_ecef_y, vecef[1])
            v_ecef_z = np.append(v_ecef_z, vecef[2])

        r_ecef_array_pt = np.array([r_ecef_x, r_ecef_y, r_ecef_z])
        r_ecef_array = np.transpose(r_ecef_array_pt)

        #-------------------For Final_Ensamble_array--------------------#
        jdf = jd1[-1]
        ttt_f = (jdf-2451545.0)/36525.0
        for i in range(0, len(Final_Ensamble_array), 1):
            # print('Final_Ensamble_array[i,:]', Final_Ensamble_array[i,:])
            recif = np.array([Final_Ensamble_array[i,0], Final_Ensamble_array[i,1], Final_Ensamble_array[i,2]])
            vecif = np.array([Final_velocity_array[i,0], Final_velocity_array[i,1], Final_velocity_array[i,2]])
            receff, veceff = eci_2_ecef(recif, vecif, ttt_f, jdf, lod, xp, yp, eqeterms, ddpsi, ddeps)
            
            r_ecef_xf = np.append(r_ecef_xf, receff[0])
            r_ecef_yf = np.append(r_ecef_yf, receff[1])
            r_ecef_zf = np.append(r_ecef_zf, receff[2])
            
            v_ecef_xf = np.append(v_ecef_xf, veceff[0])
            v_ecef_yf = np.append(v_ecef_yf, veceff[1])
            v_ecef_zf = np.append(v_ecef_zf, veceff[2])
        
        r_ecef_array_ptf = np.array([r_ecef_xf, r_ecef_yf, r_ecef_zf])
        r_ecef_arrayf = np.transpose(r_ecef_array_ptf)

        plot_lat_lon_confidence(r_ecef_arrayf, hist_flag=1, hist_bins=10)

        dt_time = str(datetime.now())
        np.savetxt(str(dt_time[0:4]) + '_' + str(dt_time[5:7]) + '_'  + str(dt_time[8:10]) + '_'\
                   + str(dt_time[11:13]) + '_' + str(dt_time[14:16]) + '_' + str(dt_time[17:19])\
                       + '.' + str(dt_time[20:26]) +  '.txt', r_ecef_array, delimiter=',',fmt='%f')
        # np.savetxt('r_ecef.txt', r_ecef_array, delimiter=',',fmt='%f')
        
        
        # plot_lat_lon_confidence(Final_Ensamble_array, hist_flag=1, hist_bins=10)
        
        # plot_lat_lon_confidence(Final_Ensamble_array)
        # plot_lat_lon_confidence(array_x, hist_flag=1, hist_bins=10)


       #--------Lat_Lon_Alt for first particle trajectory-------
        geodetic_coords_km = ecef_to_geodetic(r_ecef_array)    
        lat_lon_matrix = geodetic_coords_km[:, :2] # Latitude (column 1), Longitude (column 2)
        # lon_lat_ma trix = lat_lon_matrix[:, [1, 0]] # Longitude (column 1), Latitude (column 2)
        altitude = geodetic_coords_km[:, 2]
        np.savetxt('first_particle_trajectory_lat_lon_matrix.txt', lat_lon_matrix, delimiter=',',fmt='%f')
        np.savetxt('first_particle_trajectory_altitude.txt', altitude, delimiter=',',fmt='%f')


        geodetic_coords_km_array_x = ecef_to_geodetic(array_x)    
        lat_lon_matrix_array_x = geodetic_coords_km_array_x[:, :2] # Latitude (column 1), Longitude (column 2)
        # lon_lat_ma trix = lat_lon_matrix[:, [1, 0]] # Longitude (column 1), Latitude (column 2)
        altitude_array_x = geodetic_coords_km_array_x[:, 2]
        np.savetxt('first_particle_trajectory_lat_lon_matrix_array_x.txt', lat_lon_matrix_array_x, delimiter=',',fmt='%f')
        np.savetxt('first_particle_trajectory_altitude_array_x.txt', altitude_array_x, delimiter=',',fmt='%f')
        
        
        #---------------------------------------------------------------#
        #                                                               #   
        #                                                               #
        #                                                               #
        #---------------------------------------------------------------#
        
    print('numrows = ', len(Particle_X_Series))  
    print('\n')
    print('\n')
    print('total_loop_ep: ', total_lp_ep)
    #-------------------------------------------------------------------#
    #-------------------------------------------------------------------#

