import numpy as np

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