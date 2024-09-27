import numpy as np 
import math

undefined = float('nan')
smalle6 = 1.0e-6
smalle8 = 1.0e-8
small = 1.0e-10
smalle12 = 1.0e-12
smalle18 = 1.0e-18
infinite = math.inf
twopi = 2.0 * math.pi    
halfpi = math.pi * 0.5


def newtonnu (ecc: float, nu: float):
    """this function solves keplers equation when the true anomaly is known.
    the mean and eccentric, parabolic, or hyperbolic anomaly is also found.
    the parabolic limit at 168 is arbitrary. the hyperbolic anomaly is also
    limited. the hyperbolic sine is used because it's not double valued.

    Parameters
    ----------
    ecc : float
        eccentricity
    nu : float
        true anomaly: -2pi to 2pi rad

    Returns
    -------
    e0 : float
        eccentric anomaly: 0 to 2pi rad
    m : float
        mean anomaly: 0 to 2pi rad
    """

    e0 = undefined
    m = undefined
    small = 0.00000001
    # --------------------------- circular ------------------------
    if (abs(ecc) < small):
        m = -0.0
        e0 = -0.0
        #print("m is ", m)

    # ---------------------- elliptical -----------------------
    elif (ecc < 1.0 - small):
        sine = ((math.sqrt(1.0 -ecc*ecc) * math.sin(nu))
                / (1.0 +ecc*math.cos(nu)))
        cose = (ecc + math.cos(nu)) / (1.0  + ecc*math.cos(nu))
        e0 = math.atan2(sine, cose)
        m = e0 - ecc*math.sin(e0)
        #print("m here is ", m)

    # -------------------- hyperbolic  --------------------
    elif (ecc > 1.0 + small):
        nu_check = nu
        if nu_check > math.pi:
            nu_check = nu_check - twopi
        if (abs(nu_check)+0.00001 < math.pi-math.acos(1.0 /ecc)):
            sine = ((math.sqrt(ecc*ecc-1.0) * math.sin(nu))
                    / (1.0  + ecc*math.cos(nu)))
            e0 = math.asinh(sine)
            m = ecc*math.sinh(e0) - e0
            #print("m now is ", m)

    # ----------------- parabolic ---------------------
    else:
        nu_check = nu
        if nu_check > math.pi:
            nu_check = nu_check - twopi
        if (abs(nu_check) < 168.0*math.pi/180.0):
            e0= math.tan(nu*0.5)
            m = e0 + (e0*e0*e0)/3.0
            #print("m is ", m)

    if (ecc < 1.0):
        m = np.fmod(m, 2.0 * math.pi)
        if (m < 0.0):
            m = m + 2.0 * math.pi
        e0 = np.fmod(e0, 4.0 *math.pi)

    return e0, m


def angl(vec1: np.ndarray, vec2: np.ndarray):
    """this function calculates the angle between two vectors.

    Parameters
    ----------
    vec1 : ndarray
        vector 1
    vec2 : ndarray
        vector 2

    Returns
    -------
    theta : float
        angle between two vetors: -pi to pi, nan if undefined
    """

    small = smalle8
    magv1 = mag(vec1)
    magv2 = mag(vec2)

    if magv1*magv2 > small**2:
        temp = np.dot(vec1, vec2) / (magv1*magv2)
        if abs(temp) > 1.0:
            temp = np.sign(temp) * 1.0
        theta = math.acos(temp)
    else:
        theta=undefined
    return theta

def mag(vec: np.ndarray):
    """this function finds the magnitude of a vector. the tolerance is set to
    0.000001, thus the 1.0e-12 for the squared test of underflows.

    Parameters
    ----------
    vec : ndarray
        input vector

    Returns
    -------
    mag : float
        magnitude
    """

    temp = vec[0]**2 + vec[1]**2 + vec[2]**2

    if abs(temp) >= smalle12:
        mag = math.sqrt(temp)
    else:
        mag = 0.0
    return mag

def rv2coe(r: np.ndarray, v: np.ndarray, mu):
    """this function finds the classical orbital elements given the geocentric
    equatorial position and velocity vectors.

    Parameters
    ----------
    r : ndarray
        ijk position vector
    v : ndarray
        ijk velocity vector
    mu : float
        gravitational parameter: km3 / s2 (default set to earth)

    Returns
    -------
    p : float
        semilatus rectum: km
    a : float
        semimajor axis: km
    ecc : float
        eccentricity
    incl : float
        inclination: 0.0  to pi rad
    raan : float
        longitude of ascending node: 0.0 to 2pi rad
    argp : float
        argument of perigee: 0.0 to 2pi rad
    nu : float
        true anomaly: 0.0  to 2pi rad
    m : float
        mean anomaly: 0.0  to 2pi rad
    arglat : float
        argument of latitude: Circular Inclined: 0.0  to 2pi rad, else None
    truelon : float
        true longitude: Circular Equatorial: 0.0  to 2pi rad, else None
    lonper : float
        longitude of periapsis: Elliptical equatorial: 0.0  to 2pi rad, else None
    """

    m = undefined
    small = 1.0e-12
    magr = mag(r)
    magv = mag(v)
    # ------------------  find h n and e vectors   ----------------
   
    hbar = np.cross(r, v)
    magh = mag(hbar)
    if (magh >= small):
        nbar = np.zeros((3))
        nbar[0] = -hbar[1]
        nbar[1] = hbar[0]
        nbar[2] = 0.0
        magn = mag(nbar)
        c1 = (magv * magv) - (mu / magr)
        rdotv = np.dot(r, v)
        ebar = np.zeros(3)
        for i in range(3):
            ebar[i] = (c1 * r[i] - rdotv * v[i]) / mu
        ecc = mag(ebar)

        # ------------  find a e and semi-latus rectum   ----------
        sme = (magv * magv * 0.5) - (mu / magr)
        if (abs(sme) > small and ecc != 1.0):
            a = -mu / (2.0 * sme)
            p = a * (1 - ecc * ecc)
        else:
            a = infinite
            p = magh * magh / mu

        # -----------------  find inclination   -------------------

        hk = hbar[2] / magh
        incl = math.acos(hk)

        # --------  determine type of orbit for later use  --------
        # ------ elliptical, parabolic, hyperbolic inclined -------
        typeorbit = 'ei'
        if (ecc < small):
            # ----------------  circular equatorial ---------------
            if  (incl < small) or (abs(incl-math.pi)<small):
                typeorbit = 'ce'
            else:
                # --------------  circular inclined ---------------
                typeorbit = 'ci'
        else:
            # - elliptical, parabolic, hyperbolic equatorial --
            if  (incl < small) or (abs(incl-math.pi)<small):
                typeorbit = 'ee'

       

        # ----------  find right ascension of ascending node ------------
        if (magn > small):
            temp = nbar[0] / magn
            if (abs(temp > 1.0)):
                temp = np.sign(temp)

            raan = math.acos(temp)
            if (nbar[1] < 0.0):
                raan = twopi - raan

        else:
            raan = undefined


        # ---------------- find argument of perigee ---------------
        if (typeorbit == 'ei'):
            argp = angl(nbar, ebar)
            if (ebar[2] < 0.0):
                argp = twopi - argp
        else:
            argp = undefined

        # ------------  find true anomaly at epoch    -------------
        if typeorbit.startswith('e'):
            nu = angl(ebar, r)
            if (rdotv < 0.0):
                nu = twopi - nu

        # "True anomaly is not defined for circular orbits because
        # they have no periapsis. We can overcome this limitation by selecting a
        # direction in the orbit to replace periapsis as the location for the
        # initial measurement. Computer-software routines must account for this
        # special case." (pg 18)
        else:
            nu = undefined

        # ----  find argument of latitude - circular inclined -----
        # -- find in general cases too
        if (typeorbit == 'ci') or (typeorbit == 'ei'):
            arglat = angl(nbar, r)
            if (r[2] < 0.0):
                arglat = twopi - arglat
            m = arglat
        else:
            arglat = undefined

        # -- find longitude of perigee - elliptical equatorial ----
        if  (ecc > small) and (typeorbit == 'ee'):
            temp = ebar[0] / ecc
            if (abs(temp) > 1.0):
                temp = np.sign(temp)

            lonper = math.acos(temp)
            if (ebar[1] < 0.0):
                lonper = twopi - lonper

            if (incl > halfpi):
                lonper = twopi - lonper

        else:
            lonper = undefined

        # -------- find true longitude - circular equatorial ------
        if  (magr > small) and (typeorbit == 'ce'):
            temp = r[0] / magr
            if (abs(temp) > 1.0):
                temp = np.sign(temp)
            truelon = math.acos(temp)
            if (r[1] < 0.0):
                truelon = twopi - truelon
            if (incl > halfpi):
                truelon = twopi - truelon
            m = truelon
        else:
            truelon = undefined

        # ------------ find mean anomaly for all orbits -----------

        if typeorbit.startswith('e'):
            _, m = newtonnu(ecc, nu)


    else:
       p=None
       a=None
       ecc=None
       incl=None
       raan=None
       argp=None
       nu=None
       m=None
       arglat=None
       truelon=None
       lonper=None

    return p, a, ecc, incl, raan, argp, nu, m, arglat, truelon, lonper
