import numpy as np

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