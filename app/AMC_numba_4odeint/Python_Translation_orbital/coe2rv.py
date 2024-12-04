import numpy as np 
import math

smalle6 = 1.0e-6
smalle8 = 1.0e-8
small = 1.0e-10
smalle12 = 1.0e-12
smalle18 = 1.0e-18

def rot1 (vec: np.ndarray, xval: float):
    """this function performs a rotation about the 1st axis.

    Parameters
    ----------
    vec : ndarray
        input vector
    xval : float
        angle of rotation: rad

    Returns
    -------
    outvec: ndarray
        result vector
    """
    temp = vec[2]
    c = math.cos(xval)
    s = math.sin(xval)

    outvec = np.zeros(3)
    outvec[2] = c*vec[2] - s*vec[1]
    outvec[1] = c*vec[1] + s*temp
    outvec[0] = vec[0]
    return outvec

def rot3 (vec, xval):
    """this function performs a rotation about the 3rd axis.

    Parameters
    ----------
    vec : ndarray
        input vector
    xval : float
        angle of rotation: rad

    Returns
    -------
    outvec: ndarray
        result vector
    """

    temp = vec[1]
    c = math.cos(xval)
    s = math.sin(xval)

    outvec = np.zeros(3)
    outvec[1] = c*vec[1] - s*vec[0]
    outvec[0] = c*vec[0] + s*temp
    outvec[2] = vec[2]
    return outvec

def coe2rv(p: float, ecc: float, incl: float, omega: float, argp: float,
           nu: float, arglat: float, truelon: float, lonper: float, mu):
    """This function finds the position and velocity vectors in geocentric
    equatorial (ijk) system given the classical orbit elements.

    Parameters
    ----------
    p : float
        semilatus rectum: km
    ecc : float
        eccentricity
    incl : float
        inclination: 0.0  to pi rad
    omega : float
        longitude of ascending node: 0.0  to 2pi rad
    argp : float
        argument of pedigree: 0.0  to 2pi rad
    nu : float
        true anomaly: 0.0  to 2pi rad
    arglat : float
        argument of latitude: 0.0  to 2pi rad
    truelon : float
        true longitude: 0.0  to 2pi rad
    lonper : float
        longitude of periapsis: 0.0  to 2pi rad
    mu: float
        graviational parameter: km3/s2, default = earth mu

    Returns
    -------
    r : ndarray
        ijk position vector: km
    v : ndarray
        ijk velocity vector: km/s
    """

    # -------------------------------------------------------------
    #       determine what type of orbit is involved and set up the
    #       set up angles for the special cases.
    # -------------------------------------------------------------
    if (ecc < small):
        # ----------------  circular equatorial  ------------------
        if (incl < small) or (abs(incl - math.pi) < small):
            argp = 0.0
            omega = 0.0
            nu = truelon
        else:
            # --------------  circular inclined  ------------------
            argp = 0.0
            nu = arglat
    else:
            # ---------------  elliptical equatorial  -----------------
        if ((incl < small) or (abs(incl - math.pi) < small)):
            argp = lonper
            omega = 0.0
    
    # ----------  form pqw position and velocity vectors ----------
    cosnu = math.cos(nu)
    sinnu = math.sin(nu)
    temp = p / (1.0  + ecc * cosnu)
    rpqw = np.zeros((3))
    rpqw[0] = temp * cosnu
    rpqw[1] = temp * sinnu
    rpqw[2] = 0.0
    if (abs(p) < 0.0001):
        p = 0.0001
    vpqw = np.zeros(3)
    vpqw[0] = - sinnu * np.sqrt(mu) / np.sqrt(p)
    vpqw[1] = (ecc + cosnu) * np.sqrt(mu) / np.sqrt(p)
    vpqw[2] = 0.0

    # ----------------  perform transformation to ijk  ------------
    tempvec = rot3(rpqw, -argp)
    tempvec = rot1(tempvec, -incl)
    r = rot3(tempvec, -omega)

    tempvec = rot3(vpqw, -argp)
    tempvec = rot1(tempvec, -incl)
    v = rot3(tempvec, -omega)

    r = r.T #r = r' (transpose)
    v = v.T #v = v' (transpose)
    return r, v