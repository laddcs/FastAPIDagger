
import numpy as np
import matplotlib.pyplot as plt
# import h5py
import os
import json
import seaborn as sns
sns.set_theme(style="whitegrid")
import scipy.stats as stats
# from utils.meas_update import kalman_update, transform_point_cloud
from scipy.spatial import ConvexHull
import scipy.stats as stats
# from alphashape import alphashape
from sklearn.cluster import DBSCAN
from mpl_toolkits.axes_grid1 import make_axes_locatable
from sklearn.neighbors import NearestNeighbors
from matplotlib.patches import Ellipse
import matplotlib.transforms as transforms
# # from Python_Translation_orbital.utils.coord_transforms import ecef_to_geodetic
# # from Python_Translation_orbital.utils.PCstats import calculate_centroid, calculate_covariance_matrix      

# # ------------------------------------------------------------------------ Sriram -----------------------------------------------------------------------

def calculate_centroid(points):
    """
    Calculate the centroid of a point cloud.
    
    Parameters:
    points (numpy.ndarray): A 2D numpy array where each row represents a point and each column represents a dimension.
    
    Returns:
    numpy.ndarray: The centroid of the point cloud.
    """
    return np.mean(points, axis=0)

def calculate_covariance_matrix(points):
    """
    Calculate the covariance matrix of a point cloud.
    
    Parameters:
    points (numpy.ndarray): A 2D numpy array where each row represents a point and each column represents a dimension.
    
    Returns:
    numpy.ndarray: The covariance matrix of the point cloud.
    """
    return np.cov(points, rowvar=False)

def ecef_to_geodetic(ecef_coords_km):
    # Earth's semi-major and semi-minor axes in kilometers
    semi_major_axis_km = 6378.137  # in kilometers
    semi_minor_axis_km = 6356.752314245  # in kilometers

    # Flattening
    flattening = (semi_major_axis_km - semi_minor_axis_km) / semi_major_axis_km

    # Square of eccentricity
    eccentricity_squared = flattening * (2 - flattening)
    second_eccentricity_squared = eccentricity_squared / (1.0 - eccentricity_squared)

    # Extracting columns for x, y, z coordinates
    # print(ecef_coords_km)
    ecef_coords_km = np.array(ecef_coords_km)

    ecef_x_km = ecef_coords_km[:, 0]
    ecef_y_km = ecef_coords_km[:, 1]
    ecef_z_km = ecef_coords_km[:, 2]

    # Calculations
    p_km = np.sqrt(ecef_x_km**2 + ecef_y_km**2)
    theta = np.arctan2(ecef_z_km * semi_major_axis_km, p_km * semi_minor_axis_km)

    sin_theta = np.sin(theta)
    cos_theta = np.cos(theta)

    sin_theta_cubed = sin_theta**3
    cos_theta_cubed = cos_theta**3

    latitude = np.arctan2(ecef_z_km + second_eccentricity_squared * semi_minor_axis_km * sin_theta_cubed, 
                          p_km - eccentricity_squared * semi_major_axis_km * cos_theta_cubed)
    longitude = np.arctan2(ecef_y_km, ecef_x_km)

    v_km = semi_major_axis_km / np.sqrt(1.0 - eccentricity_squared * np.sin(latitude)**2)
    height_km = (p_km / np.cos(latitude)) - v_km

    lat_degrees = np.degrees(latitude)
    lon_degrees = np.degrees(longitude)

    return np.column_stack((lat_degrees, lon_degrees, height_km))



def point_in_ellipse(x, y, cx, cy, semi_major, semi_minor, angle_rad, ellipse_bound=1):
    x_trans = x - cx
    y_trans = y - cy
    angle_rad = np.arctan2(semi_minor * y_trans, semi_major * x_trans)
    x_proj = x_trans * np.cos(angle_rad) + y_trans * np.sin(angle_rad)
    y_proj = x_trans * np.sin(angle_rad) - y_trans * np.cos(angle_rad)    
    distance = (x_proj / semi_major) ** 2 + (y_proj / semi_minor) ** 2
    return distance <= ellipse_bound

def degrees_to_km_latitude(lat_deg):
    return lat_deg * 110.574 #km

def degrees_to_km_longitude(lon_deg, lat_deg):
    return lon_deg * (111.320 * np.cos(np.radians(lat_deg))) #km

def convert_to_serializable(obj):
    if isinstance(obj, np.ndarray):
        return {
            'data': obj.tolist(),
            'shape': obj.shape
        }
    raise TypeError("Type not serializable")

def confidence_ellipse(cov, mean, ax, chisq, facecolor='none', **kwargs):
    """
    Create a plot of the covariance confidence ellipse from mean and covariance.
    """
    pearson = cov[0, 1]/np.sqrt(cov[0, 0] * cov[1, 1])
    # Avoiding eigenval calc by using pearson coefficient
    ell_radius_x = np.sqrt(1 + pearson)
    ell_radius_y = np.sqrt(1 - pearson)
    ellipse = Ellipse((0, 0), width=ell_radius_x * 2, height=ell_radius_y * 2,
                      facecolor=facecolor, **kwargs)

    scale_x = np.sqrt(cov[0, 0] * chisq)
    mean_x = mean[0]

    scale_y = np.sqrt(cov[1, 1] * chisq)
    mean_y = mean[1]

    transf = transforms.Affine2D() \
        .rotate_deg(45) \
        .scale(scale_x, scale_y) \
        .translate(mean_x, mean_y)

    ellipse.set_transform(transf + ax.transData)
    
    semi_x = ell_radius_x * scale_x    
    semi_y = ell_radius_y * scale_y
    
    if semi_x > semi_y:
        semi_major = semi_x
        semi_minor = semi_y
    else:
        semi_major = semi_y
        semi_minor = semi_x
    
    ax.add_patch(ellipse)   
    prob = stats.chi2.cdf(chisq, df=2)
    return semi_major, semi_minor, ellipse, prob









    


# def point_in_ellipse(x, y, cx, cy, semi_major, semi_minor, angle_rad, ellipse_bound=1):
#     """
#     Check if a point (x, y) is within an ellipse centered at (cx, cy).

#     Parameters:
#     x (float): x-coordinate of the point.
#     y (float): y-coordinate of the point.
#     cx (float): x-coordinate of the ellipse center.
#     cy (float): y-coordinate of the ellipse center.
#     semi_major (float): Length of the semi-major axis of the ellipse.
#     semi_minor (float): Length of the semi-minor axis of the ellipse.
#     angle_rad (float): Rotation angle of the ellipse in radians.
#     ellipse_bound (float, optional): Bound for ellipse check, default is 1.

#     Returns:
#     bool: True if the point is inside the ellipse, False otherwise.
#     """
#     x_trans = x - cx
#     y_trans = y - cy
#     angle_rad = np.arctan2(semi_minor * y_trans, semi_major * x_trans)
#     x_proj = x_trans * np.cos(angle_rad) + y_trans * np.sin(angle_rad)
#     y_proj = x_trans * np.sin(angle_rad) - y_trans * np.cos(angle_rad)    
#     distance = (x_proj / semi_major) ** 2 + (y_proj / semi_minor) ** 2
#     return distance <= ellipse_bound

# def degrees_to_km_latitude(lat_deg):
#     """
#     Convert degrees of latitude to kilometers.

#     Parameters:
#     lat_deg (float): Latitude in degrees.

#     Returns:
#     float: Latitude in kilometers.
#     """
#     return lat_deg * 110.574  # km

# def degrees_to_km_longitude(lon_deg, lat_deg):
#     """
#     Convert degrees of longitude to kilometers.

#     Parameters:
#     lon_deg (float): Longitude in degrees.
#     lat_deg (float): Latitude in degrees.

#     Returns:
#     float: Longitude in kilometers.
#     """
#     return lon_deg * (111.320 * np.cos(np.radians(lat_deg)))  # km

# def convert_to_serializable(obj):
#     """
#     Convert a numpy array to a serializable format.

#     Parameters:
#     obj (np.ndarray): Numpy array to be serialized.

#     Returns:
#     dict: Dictionary containing the data and shape of the array.

#     Raises:
#     TypeError: If the object is not serializable.
#     """
#     if isinstance(obj, np.ndarray):
#         return {
#             'data': obj.tolist(),
#             'shape': obj.shape
#         }
#     raise TypeError("Type not serializable")

# # def calculate_concave_hull(points, alpha):
# #     """
# #     Calculate the concave hull of a set of points using the alpha shape algorithm.

# #     Parameters:
# #     points (array-like): Array of points.
# #     alpha (float): Alpha parameter for the alpha shape algorithm.

# #     Returns:
# #     Polygon: The concave hull of the points.
# #     """
# #     hull = alphashape.alphashape(points, alpha)
# #     return hull

def calculate_convex_hull(points):
    """
    Calculate the convex hull of a set of points.

    Parameters:
    points (array-like): Array of points.

    Returns:
    ConvexHull: The convex hull of the points.
    """
    hull = ConvexHull(points)
    return hull

def perform_clustering(points, eps, min_samples):
    """
    Perform DBSCAN clustering on a set of points.

    Parameters:
    points (array-like): Array of points.
    eps (float): The maximum distance between two samples for one to be considered as in the neighborhood of the other.
    min_samples (int): The number of samples in a neighborhood for a point to be considered as a core point.

    Returns:
    array: Array of cluster labels.
    """
    clustering = DBSCAN(eps=eps, min_samples=min_samples).fit(points)
    return clustering.labels_

def find_optimal_eps(data, k, plot_flag=0):
    """
    Find the optimal epsilon value for DBSCAN clustering using the maximum distance from line joining ends.

    Parameters:
    data (array-like): Array of data points.
    k (int): Number of nearest neighbors.

    Returns:
    float: The optimal epsilon value.
    """
    neighbors = NearestNeighbors(n_neighbors=k)
    neighbors_fit = neighbors.fit(data)
    distances, _ = neighbors_fit.kneighbors(data)
    distances = np.sort(distances[:, k-1], axis=0)

    p1 = np.array([0, distances[0]])
    p2 = np.array([len(distances)-1, distances[-1]])
    line_vec = p2 - p1
    line_vec_norm = line_vec / np.sqrt(np.sum(line_vec**2))
    vec_from_p1 = np.array([np.arange(len(distances)), distances]).T - p1
    scalar_proj = np.dot(vec_from_p1, line_vec_norm)
    vec_from_line = vec_from_p1 - scalar_proj[:, np.newaxis] * line_vec_norm
    dists_to_line = np.sqrt(np.sum(vec_from_line**2, axis=1))
    
    # angle_cosine = np.dot(vec_from_p1, line_vec_norm) / (np.linalg.norm(vec_from_p1, axis=1) * np.linalg.norm(line_vec_norm))
    # angle_sine = np.sqrt(1 - angle_cosine**2)
    # dists_to_line = np.linalg.norm(vec_from_p1, axis=1) * angle_sine

    elbow_index = np.argmax(dists_to_line)
    optimal_eps = distances[elbow_index]
    
    if plot_flag:            
        plt.figure(figsize=(10, 6))
        plt.plot(distances)
        plt.axvline(elbow_index, color='r', linestyle='--')
        plt.title('k-NN Distance Plot for Determining eps')
        plt.xlabel('Sample Index')
        plt.ylabel(f'{k}-NN Distance')
        plt.grid(True)
        plt.show()
   
    return optimal_eps







# def confidence_ellipse(cov, mean, ax, chisq, **kwargs):
#     """
#     Create a plot of the covariance confidence ellipse from mean and covariance.
#     """
#     pearson = cov[0, 1]/np.sqrt(cov[0, 0] * cov[1, 1])
#     # Avoiding eigenval calc by using pearson coefficient
#     ell_radius_x = np.sqrt(1 + pearson)
#     ell_radius_y = np.sqrt(1 - pearson)
#     ellipse = Ellipse((0, 0), width=ell_radius_x * 2, height=ell_radius_y * 2,
#                       **kwargs)



#     # # Extract color from kwargs or set defaults
#     # facecolor = kwargs.get('facecolor', 'blue')  # Default face colordodgerblue
#     # edgecolor = kwargs.get('edgecolor', 'black')  # Default edge color

#     # # Debug printsdodgerbluedodgerblue
#     # print(f"Facecolor: {facecolor}, Edgecolor: {edgecolor}")
    
#     # # Ensure valid color input
#     # if isinstance(facecolor, str) or (isinstance(facecolor, (list, tuple)) and len(facecolor) in [3, 4]):
#     #     ellipse = Ellipse((0, 0), width=ell_radius_x * 2, height=ell_radius_y * 2,
#     #                       facecolor=facecolor, edgecolor=edgecolor, **kwargs)
#     #     ax.add_patch(ellipse)
#     # else:
#     #     raise ValueError(f"Invalid facecolor: {facecolor}. Should be a string or a tuple of length 3 or 4.")



#     #  # Default color if not specified
#     # facecolor = kwargs.get('facecolor', 'blue')  # Change to your preferred default color
#     # edgecolor = kwargs.get('edgecolor', 'black')  # Default edge color
    
#     # # Validate color input
#     # if isinstance(facecolor, str) or len(facecolor) in [3, 4]:
#     #     ellipse = Ellipse((0, 0), width=ell_radius_x * 2, height=ell_radius_y * 2,
#     #                       facecolor=facecolor, edgecolor=edgecolor, **kwargs)
#     # else:
#     #     raise ValueError("Invalid facecolor: should be a string or a tuple of length 3 or 4")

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


def plot_lat_lon_confidence(ecef_coords_km, hist_flag=0, hist_bins=10, alpha=0.01, eps=0.5, min_samples=10):
    save_attributes = {}
    """
    Parameters:
    - ecef_coords_km (np.ndarray): A 2D array of ECEF coordinates in kilometers
    - hist_flag (int, optional): Flag to enable histogram plotting. If non-zero, a histogram will be drawn. Default is 0.
    - hist_bins (int, optional): Number of bins for the histogram. Used only if hist_flag is non-zero. Default is 10.
    - alpha (float, optional): Alpha parameter for calculating concave hull. Default is 0.01.
    - eps (float, optional): Epsilon parameter for the DBSCAN clustering algorithm. Default is 0.5. Value reset to optimal value inside function - find_optimal_eps(data, k, plot_flag)
    - min_samples (int, optional): Minimum number of samples for the DBSCAN clustering algorithm. Default is 5.

    Returns:
    - None: The function saves the plot to 'lat_lon_conf.pdf' and 'lat_lon_conf.png', and saves attributes to 'AMC_plot_data.json'.
    """
      
    # Load data and transform
    # ecef_coords_km = np.loadtxt(file_path, delimiter=',')
    geodetic_coords_km = ecef_to_geodetic(ecef_coords_km)
    save_attributes['PointCloudCartesian(ECEF)'] = ecef_coords_km
    
    lat_lon_matrix = geodetic_coords_km[:, :2] # Latitude (column 1), Longitude (column 2)
    lon_lat_matrix = lat_lon_matrix[:, [1, 0]] # Longitude (column 1), Latitude (column 2)
    save_attributes['PointCloudLatLon'] = lon_lat_matrix
    altitude = geodetic_coords_km[:, 2]
    save_attributes['PointCloudAltitude'] = altitude

    # Calculate statistics
    centroid = calculate_centroid(lon_lat_matrix)
    save_attributes['Centroid'] = centroid
    print("Centroid of Point Cloud:", centroid)
    covariance_matrix = calculate_covariance_matrix(lon_lat_matrix)
    save_attributes['CovarianceMatrix'] = covariance_matrix
    print("Covariance Matrix of Point Cloud:", covariance_matrix)

    eigenvalues, eigenvectors = np.linalg.eig(covariance_matrix)
    save_attributes['Eigenvalues'] = eigenvalues
    save_attributes['Eigenvectors'] = eigenvectors


    np.savetxt('lat_lon_matrix.txt', lat_lon_matrix, delimiter=',',fmt='%f')

    np.savetxt('altitude.txt', altitude, delimiter=',',fmt='%f')

    # # Calculate the concave hull
    # concave_hull = calculate_concave_hull(lon_lat_matrix, alpha)
    # save_attributes['ConcaveHull'] = concave_hull

    # Calculate the convex hull
    convex_hull = calculate_convex_hull(lon_lat_matrix)
    save_attributes['Boundary'] = lon_lat_matrix[convex_hull.vertices, :]

    # Perform clustering
    eps = find_optimal_eps(geodetic_coords_km, min_samples, 0)
    labels = perform_clustering(lon_lat_matrix, eps, min_samples)
    # save_attributes['ClusterLabels'] = labels

    # Plotting section
    fig, ax = plt.subplots()
    figManager = plt.get_current_fig_manager()
    # figManager.window.showMaximized()
    dpi = figManager.canvas.figure.dpi
    fig_width, fig_height = int(7 * dpi), int(7 * dpi) # in inches

    # figManager.window.setGeometry(100, 100, fig_width, fig_height)
    
    # Draw histogram
    if hist_flag:
        hist = sns.histplot(x=lon_lat_matrix[:, 0], y=lon_lat_matrix[:, 1], bins=hist_bins, pthresh=.1, 
                     cmap=sns.light_palette("blue", as_cmap=True), stat="percent", 
                     cbar=False, cbar_kws=dict(shrink=.75, label='Percent'), alpha=0.7)
        divider = make_axes_locatable(ax)
        
    # sns.scatterplot(x=lon_lat_matrix[:, 0], y=lon_lat_matrix[:, 1], s=7, color="0.05", label='Point Cloud')
    
    # # Draw concave hull
    # if concave_hull:
    #     if isinstance(concave_hull, Polygon):
    #         x, y = concave_hull.exterior.xy
    #         ax.plot(x, y, color='red', label='Concave Hull')

    # Draw convex hull
    # if convex_hull:
    #     for simplex in convex_hull.simplices:
    #         ax.plot(lon_lat_matrix[simplex, 0], lon_lat_matrix[simplex, 1], 'k-')
    #     ax.plot(lon_lat_matrix[convex_hull.vertices, 0], lon_lat_matrix[convex_hull.vertices, 1], 'k-', label='Boundary')
    #     ax.plot(lon_lat_matrix[convex_hull.vertices[0], 0], lon_lat_matrix[convex_hull.vertices[0], 1], 'k-')


    # Draw clusters
    unique_labels = set(labels)
    colors = plt.cm.Spectral(np.linspace(0, 1, len(unique_labels)))
    for k, col in zip(unique_labels, colors):        
        class_member_mask = (labels == k)
        xy = lon_lat_matrix[class_member_mask]        
        if k == -1:
            col = 'k'  # Black used for outlier.
            sns.scatterplot(x=xy[:, 0], y=xy[:, 1], s=7, color=col, label='Outliers')
            # cluster_hull = calculate_convex_hull(xy)
            # for simplex in cluster_hull.simplices:
            #     ax.plot(xy[simplex, 0], xy[simplex, 1], '-', color=col)
        if k != -1:
            sns.scatterplot(x=xy[:, 0], y=xy[:, 1], s=7, color=col, label=f'Cluster {k+1}')
            # cluster_hull = calculate_convex_hull(xy)
            # save_attributes[f'Boundary Cluster {k+1}'] = lon_lat_matrix[cluster_hull.vertices, :]
            # for simplex in cluster_hull.simplices:
            #     ax.plot(xy[simplex, 0], xy[simplex, 1], '-', color=col)



    # Draw ellipses
    # for i in range(2):
    #     eigenvec_rotated = eigenvectors[:, i] 
    #     eig_angle = np.arctan2(eigenvec_rotated[1], eigenvec_rotated[0])
    #     ax.arrow(centroid[0], centroid[1], 
    #              np.sqrt(eigenvalues[i]) * np.cos(eig_angle), np.sqrt(eigenvalues[i]) * np.sin(eig_angle),
    #              head_width=0.0015, head_length=0.003, fc='k', ec='k')

    confidence_levels = [0.99, 0.95, 0.90, 0.80, 0.60]
    colors = ['black', 'royalblue', 'blue', 'mediumblue', 'darkblue']
    alphas = [0.2, 0.15, 0.2, 0.25, 0.3]

    ellipses = []
    
    # for confidence, color, alpha in zip(confidence_levels, colors, alphas):
    #     semi_major, semi_minor, ellipse, probability = confidence_ellipse(
    #         covariance_matrix, centroid, ax, chisq=stats.chi2.ppf(confidence, df=2), 
    #         facecolor=(color, alpha), edgecolor='black', alpha=None, linewidth=1
    #     )
    #     ellipses.append(ellipse)
    #     save_attributes[f'{int(confidence*100)}%_Ellipse_Axis(Major,Minor)(deg)'] = [semi_major, semi_minor]
        

    

    for confidence, color, alpha in zip(confidence_levels, colors, alphas):
        semi_major, semi_minor, ellipse, probability = confidence_ellipse(
        covariance_matrix, centroid, ax, chisq=stats.chi2.ppf(confidence, df=2), 
        facecolor=color, edgecolor='black', alpha=alpha, linewidth=1  # Use alpha here
    )
    ellipses.append(ellipse)
    save_attributes[f'{int(confidence*100)}%_Ellipse_Axis(Major,Minor)(deg)'] = [semi_major, semi_minor]


    
    # Draw the rest and insert legend
    ax.scatter(centroid[0], centroid[1], color='red', label='Centroid')
    handles, labels = ax.get_legend_handles_labels()
    handles.extend(ellipses)
    labels.extend([f'{int(conf*100)}%' for conf in confidence_levels])
    ax.legend(handles, labels, prop={'weight':'bold','size':'10'})
    
    # Label everything
    plt.ylabel('Latitude (deg)', fontweight='bold', fontsize=10)
    plt.xlabel('Longitude (deg)', fontweight='bold', fontsize=10)
    plt.xticks(rotation=30, fontsize=10) # to rotate tick labels
    plt.yticks(rotation=30, fontsize=10)
    plt.gca().xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f'{x:.2f}'))
    plt.gca().yaxis.set_major_formatter(plt.FuncFormatter(lambda y, _: f'{y:.2f}'))
    plt.title('Lat-Lon Confidence Plot', fontweight='bold',fontsize=10)
    plt.grid(True)
    
    # Draw color bar last for histogram to not mess labels
    if hist_flag:
        cax = divider.append_axes("right", size="2%", pad=0.2)
        cbar = plt.colorbar(hist.collections[0], cax=cax)
        cbar.set_label('Percent', fontweight='bold',fontsize=10)
        cbar.ax.yaxis.set_tick_params(labelsize=8)
        cbar.ax.set_yticklabels(cbar.ax.get_yticklabels(), fontweight='bold')

    # Save section
    plt.tight_layout()
    # plt.savefig('lat_lon_conf' + r'.pdf', bbox_inches='tight')
    # plt.savefig('lat_lon_conf' + r'.png', bbox_inches='tight')
    plt.savefig("Lat_Lon_confidence_plot.png")
    
    # for confidence in confidence_levels:
    #     semi_major, semi_minor = save_attributes[f'{int(confidence*100)}%_Ellipse_Axis(Major,Minor)(deg)']
    #     save_attributes[f'{int(confidence*100)}%_Ellipse_Axis(Major,Minor)(km)'] = [
    #         degrees_to_km_longitude(semi_major, semi_minor), degrees_to_km_latitude(semi_minor)
    #     ]
    
    # Save attributes to JSON
    plt_attributes_file = 'AMC_plot_data.json'
    with open(plt_attributes_file, 'w') as json_file:
        json.dump(save_attributes, json_file, default=convert_to_serializable, indent=4)       
    
    # plt.show()

