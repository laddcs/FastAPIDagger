# -*- coding: utf-8 -*-
"""
Created on Thu May 16 11:20:02 2024

@author: abhij
"""

import numpy as np
from skyfield.api import Topos, load
from datetime import datetime
from skyfield.api import EarthSatellite
from skyfield.api import load, wgs84
from datetime import datetime, timezone
from skyfield import api
from skyfield.constants import AU_KM, AU_M

from pytz import timezone
eastern = timezone('US/Eastern')



def TLE_to_ECI():
    # myfile = open("iss.txt", "r")
    # myfile = open("gmv_NYC.txt")
    myfile = open("gmv_NYC_2.txt")
    # myfile = open("gmv_Chicago.txt")
    # myfile = open("Starship_launch_4.txt")
    # myfile = open("gmv_tle.txt")
    # myfile = open("gmv_San_francisco.txt")
    # myfile = open("gmv_SF_1.txt")
    # myfile = open("gmv_San_francisco_full_orbit.txt")
    # myfile = open("gmv_London.txt")
    # myfile = open("gmv_Paris.txt")
    # myfile = open("gmv_Tokyo.txt")
    
    # myfile = open("GOES.txt")
    # myfile = open("GOES_payload.txt")
    myline = myfile.readlines()
    lines = len(myline)
    line_no = 0
    
    # num_lines = sum([1 for i in open("iss.txt","r").readlines() if i.strip()])
    # print('num_lines: ', num_lines)
    
    for line in myline:
        # if not line.strip():
        #     continue
        if (line_no == lines-2):
            line1 = line
        if (line_no == lines-1):
            line2 = line
        line_no = line_no + 1
        
    myfile.close() 
    
    
    #---------------------------------Datetime-------------------------------------
    s_y = line1[18:20]
    year = '20' + s_y
    print('year ', year)
    
    # initializing day number
    day_num = line1[20:23]
     
    # print day number
    print("The day number : " + str(day_num))
     
    # adjusting day num
    day_num.rjust(3 + len(day_num), '0')
      
    # converting to date
    res = datetime.strptime(year + "-" + day_num, "%Y-%j").strftime("%m-%d-%Y")
     
    # printing result
    print("Resolved date : " + str(res))
    print("Resolved date : " + res[3:5])
    
    mon = res[0:2]
    daY = res[3:5]
    
    daY = daY.replace("0", "")
    print("mon : ", mon)


    #-------------------------------Ballistic Co-efficient-------------------------
    BC = line1[34:43]
    BC = '0' + BC
    print("BC : " , BC)
    #-------------------------------Time_calculation-------------------------------
    
    time_decimal = line1[23:32]
    time_decimal = '0' + time_decimal
    print("time_decimal : ", time_decimal)
    
    time_decimal = float(time_decimal)
    
    sec = (time_decimal*8.64e+7)/1000
    print('-------sec-------', sec)
    
    hrs = np.linspace(0, 24, 25)
    minu = np.linspace(0, 60, 61)
    for i in range(0,len(hrs)):
        # print('Hours----: ', hrs[i])  
        calc_hr = sec - 3600*hrs[i]
        if (calc_hr < 3600):
            break
      
    for j in range(0,len(minu)):
        calc_min = calc_hr - 60*minu[j]
        if (calc_min < 60):
            break
        
    print('Hours: ', hrs[i])  
    print('Minutes: ', minu[j])
    print('Seconds: ', calc_min)
    
    #----------------------------Conversion_to_float-------------------------------
    
    year = float(year)
    month = float(mon)
    day = float(daY)
    hours = float(hrs[i])
    minutes = float(minu[j])
    seconds = float(calc_min)
    
    #----------------------------------------------------------------
    satellites = EarthSatellite(line1, line2, 'ISS (ZARYA)')
    ts = api.load.timescale()
    # print('ts: ', ts)
    # t = ts.utc(2024, 5, 30, 1, 18, 30.999)
    t = ts.utc(year, month, day, hours, minutes, seconds)
    p = satellites.at(t)
    r_ECI = p.position.km
    print('r_ECI: ', r_ECI)      #------------eci------------
    
    v_ECI = p.velocity.km_per_s  
    # print('v_ECI: ', v_ECI )
    
    return r_ECI, v_ECI, year, month, day, hours, minutes, seconds, BC







































































# # -*- coding: utf-8 -*-
# """
# Created on Thu May 16 11:20:02 2024

# @author: abhij
# """

# import numpy as np
# from skyfield.api import Topos, load
# from datetime import datetime
# from skyfield.api import EarthSatellite
# from skyfield.api import load, wgs84
# from datetime import datetime, timezone
# from skyfield import api
# from skyfield.constants import AU_KM, AU_M

# from pytz import timezone
# eastern = timezone('US/Eastern')
# import math
# import numpy as np
# opsmode = 'a'
# arcsec2rad = math.pi / (3600.0 * 180)
# rad2arcsec = 1 / arcsec2rad
# rad2deg = 180.0 / math.pi
# ###added
# deg2rad = math.pi / 180.0   
# twopi = 2.0 * math.pi    
# whichconst = 'wgs72'
# eqeterms = 2
# undefined = float('nan')
# smalle6 = 1.0e-6
# smalle8 = 1.0e-8
# small = 1.0e-10
# smalle12 = 1.0e-12
# smalle18 = 1.0e-18
# earthrot = 7.292115e-5     # rad /s  old 7.29211514670698e-05
# mu = 398600.4415    
# infinite = math.inf
# halfpi = math.pi * 0.5
# # -*- coding: utf-8 -*-
# """
# Created on Wed Jul 17 00:56:18 2024

# @author: abhij
# """



# def rot1 (vec: np.ndarray, xval: float):
#     """this function performs a rotation about the 1st axis.

#     Parameters
#     ----------
#     vec : ndarray
#         input vector
#     xval : float
#         angle of rotation: rad

#     Returns
#     -------
#     outvec: ndarray
#         result vector
#     """
#     temp = vec[2]
#     c = math.cos(xval)
#     s = math.sin(xval)

#     outvec = np.zeros(3)
#     outvec[2] = c*vec[2] - s*vec[1]
#     outvec[1] = c*vec[1] + s*temp
#     outvec[0] = vec[0]
#     return outvec



# # ------------------------------------------------------------------------------
# #
# #                            function rot2
# #
# #  this function performs a rotation about the 2nd axis.
# #
# #  author        : david vallado                  719-573-2600   27 may 2002
# #
# #  revisions
# #                -
# #
# #  inputs          description                    range / units
# #    vec         - input vector
# #    xval        - angle of rotation              rad
# #
# #  outputs       :
# #    outvec      - vector result
# #
# #  locals        :
# #    c           - cosine of the angle xval
# #    s           - sine of the angle xval
# #    temp        - temporary extended value
# #
# #  coupling      :
# #    none.
# #
# # [outvec] = rot2 (vec, xval)
# # ----------------------------------------------------------------------------- }

# def rot2(vec, xval):
#     """this function performs a rotation about the 2nd axis.

#     Parameters
#     ----------
#     vec : ndarray
#         input vector
#     xval : float
#         angle of rotation: rad

#     Returns
#     -------
#     outvec: ndarray
#         result vector
#     """
#     temp = vec[2]
#     c = math.cos(xval)
#     s = math.sin(xval)

#     outvec = np.zeros(3)
#     outvec[2] = c*vec[2] + s*vec[0]
#     outvec[0] = c*vec[0] - s*temp
#     outvec[1] = vec[1]
#     return outvec

# # ------------------------------------------------------------------------------
# #
# #                            function rot3
# #
# #  this function performs a rotation about the 3rd axis.
# #
# #  author        : david vallado                  719-573-2600   27 may 2002
# #
# #  revisions
# #                -
# #
# #  inputs          description                    range / units
# #    vec         - input vector
# #    xval        - angle of rotation              rad
# #
# #  outputs       :
# #    outvec      - vector result
# #
# #  locals        :
# #    c           - cosine of the angle xval
# #    s           - sine of the angle xval
# #    temp        - temporary extended value
# #
# #  coupling      :
# #    none.
# #
# # [outvec] = rot3 (vec, xval)
# # ----------------------------------------------------------------------------- }

# def rot3 (vec, xval):
#     """this function performs a rotation about the 3rd axis.

#     Parameters
#     ----------
#     vec : ndarray
#         input vector
#     xval : float
#         angle of rotation: rad

#     Returns
#     -------
#     outvec: ndarray
#         result vector
#     """

#     temp = vec[1]
#     c = math.cos(xval)
#     s = math.sin(xval)

#     outvec = np.zeros(3)
#     outvec[1] = c*vec[1] - s*vec[0]
#     outvec[0] = c*vec[0] + s*temp
#     outvec[2] = vec[2]
#     return outvec

# def coe2rv(p: float, ecc: float, incl: float, omega: float, argp: float,
#            nu: float, arglat: float, truelon: float, lonper: float, mu):
#     """This function finds the position and velocity vectors in geocentric
#     equatorial (ijk) system given the classical orbit elements.

#     Parameters
#     ----------
#     p : float
#         semilatus rectum: km
#     ecc : float
#         eccentricity
#     incl : float
#         inclination: 0.0  to pi rad
#     omega : float
#         longitude of ascending node: 0.0  to 2pi rad
#     argp : float
#         argument of pedigree: 0.0  to 2pi rad
#     nu : float
#         true anomaly: 0.0  to 2pi rad
#     arglat : float
#         argument of latitude: 0.0  to 2pi rad
#     truelon : float
#         true longitude: 0.0  to 2pi rad
#     lonper : float
#         longitude of periapsis: 0.0  to 2pi rad
#     mu: float
#         graviational parameter: km3/s2, default = earth mu

#     Returns
#     -------
#     r : ndarray
#         ijk position vector: km
#     v : ndarray
#         ijk velocity vector: km/s
#     """

#     # -------------------------------------------------------------
#     #       determine what type of orbit is involved and set up the
#     #       set up angles for the special cases.
#     # -------------------------------------------------------------
#     if (ecc < small):
#         # ----------------  circular equatorial  ------------------
#         if (incl < small) or (abs(incl - math.pi) < small):
#             argp = 0.0
#             omega = 0.0
#             nu = truelon
#         else:
#             # --------------  circular inclined  ------------------
#             argp = 0.0
#             nu = arglat
#     else:
#             # ---------------  elliptical equatorial  -----------------
#         if ((incl < small) or (abs(incl - math.pi) < small)):
#             argp = lonper
#             omega = 0.0
    
#     # ----------  form pqw position and velocity vectors ----------
#     cosnu = math.cos(nu)
#     sinnu = math.sin(nu)
#     temp = p / (1.0  + ecc * cosnu)
#     rpqw = np.zeros((3))
#     rpqw[0] = temp * cosnu
#     rpqw[1] = temp * sinnu
#     rpqw[2] = 0.0
#     if (abs(p) < 0.0001):
#         p = 0.0001
#     vpqw = np.zeros(3)
#     vpqw[0] = - sinnu * np.sqrt(mu) / np.sqrt(p)
#     vpqw[1] = (ecc + cosnu) * np.sqrt(mu) / np.sqrt(p)
#     vpqw[2] = 0.0

#     # ----------------  perform transformation to ijk  ------------
#     tempvec = rot3(rpqw, -argp)
#     tempvec = rot1(tempvec, -incl)
#     r = rot3(tempvec, -omega)

#     tempvec = rot3(vpqw, -argp)
#     tempvec = rot1(tempvec, -incl)
#     v = rot3(tempvec, -omega)

#     r = r.T #r = r' (transpose)
#     v = v.T #v = v' (transpose)
#     return r, v

# def newtonnu (ecc: float, nu: float):
#     """this function solves keplers equation when the true anomaly is known.
#     the mean and eccentric, parabolic, or hyperbolic anomaly is also found.
#     the parabolic limit at 168 is arbitrary. the hyperbolic anomaly is also
#     limited. the hyperbolic sine is used because it's not double valued.

#     Parameters
#     ----------
#     ecc : float
#         eccentricity
#     nu : float
#         true anomaly: -2pi to 2pi rad

#     Returns
#     -------
#     e0 : float
#         eccentric anomaly: 0 to 2pi rad
#     m : float
#         mean anomaly: 0 to 2pi rad
#     """

#     e0 = undefined
#     m = undefined
#     small = 0.00000001
#     # --------------------------- circular ------------------------
#     if (abs(ecc) < small):
#         m = -0.0
#         e0 = -0.0
#         #print("m is ", m)

#     # ---------------------- elliptical -----------------------
#     elif (ecc < 1.0 - small):
#         sine = ((math.sqrt(1.0 -ecc*ecc) * math.sin(nu))
#                 / (1.0 +ecc*math.cos(nu)))
#         cose = (ecc + math.cos(nu)) / (1.0  + ecc*math.cos(nu))
#         e0 = math.atan2(sine, cose)
#         m = e0 - ecc*math.sin(e0)
#         #print("m here is ", m)

#     # -------------------- hyperbolic  --------------------
#     elif (ecc > 1.0 + small):
#         nu_check = nu
#         if nu_check > math.pi:
#             nu_check = nu_check - twopi
#         if (abs(nu_check)+0.00001 < math.pi-math.acos(1.0 /ecc)):
#             sine = ((math.sqrt(ecc*ecc-1.0) * math.sin(nu))
#                     / (1.0  + ecc*math.cos(nu)))
#             e0 = math.asinh(sine)
#             m = ecc*math.sinh(e0) - e0
#             #print("m now is ", m)

#     # ----------------- parabolic ---------------------
#     else:
#         nu_check = nu
#         if nu_check > math.pi:
#             nu_check = nu_check - twopi
#         if (abs(nu_check) < 168.0*math.pi/180.0):
#             e0= math.tan(nu*0.5)
#             m = e0 + (e0*e0*e0)/3.0
#             #print("m is ", m)

#     if (ecc < 1.0):
#         m = np.fmod(m, 2.0 * math.pi)
#         if (m < 0.0):
#             m = m + 2.0 * math.pi
#         e0 = np.fmod(e0, 4.0 *math.pi)

#     return e0, m

# def mag(vec: np.ndarray):
#     """this function finds the magnitude of a vector. the tolerance is set to
#     0.000001, thus the 1.0e-12 for the squared test of underflows.

#     Parameters
#     ----------
#     vec : ndarray
#         input vector

#     Returns
#     -------
#     mag : float
#         magnitude
#     """

#     temp = vec[0]**2 + vec[1]**2 + vec[2]**2

#     if abs(temp) >= smalle12:
#         mag = math.sqrt(temp)
#     else:
#         mag = 0.0
#     return mag


# def angl(vec1: np.ndarray, vec2: np.ndarray):
#     """this function calculates the angle between two vectors.

#     Parameters
#     ----------
#     vec1 : ndarray
#         vector 1
#     vec2 : ndarray
#         vector 2

#     Returns
#     -------
#     theta : float
#         angle between two vetors: -pi to pi, nan if undefined
#     """

#     small = smalle8
#     magv1 = mag(vec1)
#     magv2 = mag(vec2)

#     if magv1*magv2 > small**2:
#         temp = np.dot(vec1, vec2) / (magv1*magv2)
#         if abs(temp) > 1.0:
#             temp = np.sign(temp) * 1.0
#         theta = math.acos(temp)
#     else:
#         theta=undefined
#     return theta

# def rv2coe(r: np.ndarray, v: np.ndarray, mu):
#     """this function finds the classical orbital elements given the geocentric
#     equatorial position and velocity vectors.

#     Parameters
#     ----------
#     r : ndarray
#         ijk position vector
#     v : ndarray
#         ijk velocity vector
#     mu : float
#         gravitational parameter: km3 / s2 (default set to earth)

#     Returns
#     -------
#     p : float
#         semilatus rectum: km
#     a : float
#         semimajor axis: km
#     ecc : float
#         eccentricity
#     incl : float
#         inclination: 0.0  to pi rad
#     raan : float
#         longitude of ascending node: 0.0 to 2pi rad
#     argp : float
#         argument of perigee: 0.0 to 2pi rad
#     nu : float
#         true anomaly: 0.0  to 2pi rad
#     m : float
#         mean anomaly: 0.0  to 2pi rad
#     arglat : float
#         argument of latitude: Circular Inclined: 0.0  to 2pi rad, else None
#     truelon : float
#         true longitude: Circular Equatorial: 0.0  to 2pi rad, else None
#     lonper : float
#         longitude of periapsis: Elliptical equatorial: 0.0  to 2pi rad, else None
#     """

#     m = undefined
#     small = 1.0e-12
#     magr = mag(r)
#     magv = mag(v)
#     # ------------------  find h n and e vectors   ----------------
   
#     hbar = np.cross(r, v)
#     magh = mag(hbar)
#     if (magh >= small):
#         nbar = np.zeros((3))
#         nbar[0] = -hbar[1]
#         nbar[1] = hbar[0]
#         nbar[2] = 0.0
#         magn = mag(nbar)
#         c1 = (magv * magv) - (mu / magr)
#         rdotv = np.dot(r, v)
#         ebar = np.zeros(3)
#         for i in range(3):
#             ebar[i] = (c1 * r[i] - rdotv * v[i]) / mu
#         ecc = mag(ebar)

#         # ------------  find a e and semi-latus rectum   ----------
#         sme = (magv * magv * 0.5) - (mu / magr)
#         if (abs(sme) > small and ecc != 1.0):
#             a = -mu / (2.0 * sme)
#             p = a * (1 - ecc * ecc)
#         else:
#             a = infinite
#             p = magh * magh / mu

#         # -----------------  find inclination   -------------------

#         hk = hbar[2] / magh
#         incl = math.acos(hk)

#         # --------  determine type of orbit for later use  --------
#         # ------ elliptical, parabolic, hyperbolic inclined -------
#         typeorbit = 'ei'
#         if (ecc < small):
#             # ----------------  circular equatorial ---------------
#             if  (incl < small) or (abs(incl-math.pi)<small):
#                 typeorbit = 'ce'
#             else:
#                 # --------------  circular inclined ---------------
#                 typeorbit = 'ci'
#         else:
#             # - elliptical, parabolic, hyperbolic equatorial --
#             if  (incl < small) or (abs(incl-math.pi)<small):
#                 typeorbit = 'ee'

       

#         # ----------  find right ascension of ascending node ------------
#         if (magn > small):
#             temp = nbar[0] / magn
#             if (abs(temp > 1.0)):
#                 temp = np.sign(temp)

#             raan = math.acos(temp)
#             if (nbar[1] < 0.0):
#                 raan = twopi - raan

#         else:
#             raan = undefined


#         # ---------------- find argument of perigee ---------------
#         if (typeorbit == 'ei'):
#             argp = angl(nbar, ebar)
#             if (ebar[2] < 0.0):
#                 argp = twopi - argp
#         else:
#             argp = undefined

#         # ------------  find true anomaly at epoch    -------------
#         if typeorbit.startswith('e'):
#             nu = angl(ebar, r)
#             if (rdotv < 0.0):
#                 nu = twopi - nu

#         # "True anomaly is not defined for circular orbits because
#         # they have no periapsis. We can overcome this limitation by selecting a
#         # direction in the orbit to replace periapsis as the location for the
#         # initial measurement. Computer-software routines must account for this
#         # special case." (pg 18)
#         else:
#             nu = undefined

#         # ----  find argument of latitude - circular inclined -----
#         # -- find in general cases too
#         if (typeorbit == 'ci') or (typeorbit == 'ei'):
#             arglat = angl(nbar, r)
#             if (r[2] < 0.0):
#                 arglat = twopi - arglat
#             m = arglat
#         else:
#             arglat = undefined

#         # -- find longitude of perigee - elliptical equatorial ----
#         if  (ecc > small) and (typeorbit == 'ee'):
#             temp = ebar[0] / ecc
#             if (abs(temp) > 1.0):
#                 temp = np.sign(temp)

#             lonper = math.acos(temp)
#             if (ebar[1] < 0.0):
#                 lonper = twopi - lonper

#             if (incl > halfpi):
#                 lonper = twopi - lonper

#         else:
#             lonper = undefined

#         # -------- find true longitude - circular equatorial ------
#         if  (magr > small) and (typeorbit == 'ce'):
#             temp = r[0] / magr
#             if (abs(temp) > 1.0):
#                 temp = np.sign(temp)
#             truelon = math.acos(temp)
#             if (r[1] < 0.0):
#                 truelon = twopi - truelon
#             if (incl > halfpi):
#                 truelon = twopi - truelon
#             m = truelon
#         else:
#             truelon = undefined

#         # ------------ find mean anomaly for all orbits -----------

#         if typeorbit.startswith('e'):
#             _, m = newtonnu(ecc, nu)


#     else:
#        p=None
#        a=None
#        ecc=None
#        incl=None
#        raan=None
#        argp=None
#        nu=None
#        m=None
#        arglat=None
#        truelon=None
#        lonper=None

#     return p, a, ecc, incl, raan, argp, nu, m, arglat, truelon, lonper

# def sec2hms(utsec: float):
#     """this function converts seconds from the beginning of the day into hours,
#     minutes and seconds.

#     Parameters
#     ----------
#     utsec : float
#         seconds from beginning of day: 0 to 86400

#     Returns
#     -------
#     hr: int
#         hours: 0 to 23
#     min: int
#         minutes: 0 to 59
#     sec: float
#         seconds: 0 to 59.99
#     """
#     temp = utsec / 3600.0
#     hr = np.fix(temp)
#     min = np.fix((temp - hr) * 60.0)
#     sec = (temp - hr - min/60.0) * 3600.0
#     return hr, min, sec

# def precess(ttt: float, opt: str):
#     """this function calulates the transformation matrix that accounts for the
#     effects of precession. both the 1980 and 2006 theories are handled. note
#     that the required parameters differ a little.

#     Parameters
#     ----------
#     ttt : float
#         julian centuries of tt: centuries
#     opt : str
#         method option: '50', '80', '06'

#     Returns
#     -------
#     prec : ndarray
#         transformation matrix for mod - j2000 (80 only)
#     psia : float
#         cannonical precession angle: rad (2006 only)
#     wa : float
#         cannonical precession angle: rad (2006 only)
#     ea : float
#         cannonical precession angle: rad (2006 only)
#     xa : float
#         cannonical precession angle: rad (2006 only)
#     """

#     ttt2 = ttt * ttt
#     ttt3 = ttt2 * ttt

#     prec = np.eye(3)

#     # ------------------- fk4 b1950 precession angles --------------------
#     if (opt == '50'):

#         '''
#         % ---- Seidelmann pg 107
#         % for these calls, ttt will come in with the current jd
#         %            t1 = 0.0 %(ttt - 2433282.42345905)/365242.198782  % set start as B1850, 0.0 to simplify
#         %            t2 = (ttt - 2396758.203)/365242.198782  % uses B1850
#         %            ttt = t2 - t1
#         %            ttt2 = ttt * ttt
#         %            ttt3 = ttt * ttt2
#         %            fprintf(1, '50prec %15.9f  \n', ttt)
#         % exp supp 61 pg 38
#         %            psia = 50.3708 + 0.0050 * ttt
#         %            wa = 0.0
#         %            ea = 0.0
#         %            xa = 0.1247 - 0.0188 * ttt
#         %            zeta = (23035.545 + 139.720*t1 + 0.060 *t1*t1)*ttt + (30.240-0.270*t1)*ttt2 + 17.995*ttt3 % "
#         %            theta = (20051.12 - 85.29*t1 - 0.37 *t1*t1)*ttt + (-42.65-0.37*t1)*ttt2 - 41.80*ttt3
#         %            z = (23035.545 + 139.720*t1 + 0.060 *t1*t1)*ttt + (109.480+0.390*t1)*ttt2 + 18.325*ttt3
#         '''

#         # ---- Newcomb Exp Supp 61 approach, but see GTDS pg 3-17
#         # Exp Supp 61 says use 1900? but gtds says use 1950.
#         # for these calls, ttt will come in with the current jd
#         t1 = 0.0 #(ttt - 2415020.31352)/36524.2198782  # set start as B1900, 0.0 to simplify
#         #            t2 = (ttt - 2415020.31352)/36525  # uses B1900
#         t2 = (ttt - 2433282.42345905)/36525  # uses B1950
#         #            ttt = t2 - t1
#         #            ttt2 = ttt * ttt
#         #            ttt3 = ttt * ttt2
#         # exp supp 61 pg 38
#         psia = 50.3708 + 0.0050 * ttt
#         wa = 0.0 # not sure which one is which...
#         ea = 84428.26 - 46.845*ttt - 0.00059*ttt2 + 0.00181*ttt3
#         xa = 0.1247 - 0.0188 * ttt
#         print('50prec %15.9f  \n' % ttt)
#         # seems like Exp supp 61 is ok with 1900 as epoch, and Seidlemann is ok with listed measr,
#         #            zeta = (2304.25 + 1.396*t1)*ttt + 0.302*ttt2 + 0.018*ttt3 # "
#         #            theta = (2004.682 - 0.853*t1)*ttt -0.426*ttt2 - 0.042*ttt3
#         #            z = (2304.25 + 1.396*t1)*ttt + 1.093*ttt2 + 0.018*ttt3
#         # GTDS pg 3-17 using days from 1950 - avoids long rpecession
#         # constants...
#         zeta = 2304.9969*ttt + 0.302*ttt2 + 0.01808*ttt3 # "
#         theta = 2004.2980*ttt -0.425936*ttt2 - 0.0416*ttt3
#         z = 2304.9969*ttt + 1.092999*ttt2 + 0.0192*ttt3


#         # tp-008 36-45
#         # ttt is tropical centruies from 1950 36524.22 days
#         prec = np.zeros((3, 3))
#         prec[0, 0] = 1.0 - 2.9696e-4 * ttt2 - 1.3e-7 * ttt3
#         prec[0, 1] = 2.234941e-2 * ttt + 6.76e-6 * ttt2 - 2.21e-6 * ttt3
#         prec[0, 2] = 9.7169e-3 * ttt - 2.07e-6 * ttt2 - 9.6e-7 * ttt3
#         prec[1, 0] = -prec[0, 1]
#         prec[1, 1] = 1.0 - 2.4975e-4 * ttt2 - 1.5e-7 * ttt3
#         prec[1, 2] = - 1.0858e-4 * ttt2
#         prec[2, 0] = -prec[0, 2]
#         prec[2, 1] = prec[1, 2]
#         prec[2, 2] = 1.0 - 4.721e-5 * ttt2


#         # pass these back out for testing
#         psia = zeta
#         wa = theta
#         ea = z
#         # ------------------- iau 76 precession angles --------------------
#     elif (opt == '80'):
#         #     fprintf(1, '80prec %15.9f  \n', ttt)
#         psia = 5038.7784*ttt - 1.07259*ttt2 - 0.001147*ttt3 # "
#         wa = 84381.448 + 0.05127*ttt2 - 0.007726*ttt3
#         ea = 84381.448 - 46.8150*ttt - 0.00059*ttt2 + 0.001813*ttt3
#         xa = 10.5526*ttt - 2.38064*ttt2 - 0.001125*ttt3

#         zeta = 2306.2181*ttt + 0.30188*ttt2 + 0.017998*ttt3 # "
#         theta = 2004.3109*ttt - 0.42665*ttt2 - 0.041833*ttt3
#         z = 2306.2181*ttt + 1.09468*ttt2 + 0.018203*ttt3
#         # ------------------ iau 06 precession angles -------------------
#     else:
#         oblo = 84381.406 # "
#         psia = ((((-0.0000000951 * ttt + 0.000132851) * ttt - 0.00114045)
#                     * ttt - 1.0790069) * ttt + 5038.481507) * ttt # "
#         wa = ((((0.0000003337 * ttt - 0.000000467) * ttt - 0.00772503)
#                     * ttt + 0.0512623) * ttt -    0.025754) * ttt + oblo
#         ea = ((((-0.0000000434 * ttt - 0.000000576) * ttt + 0.00200340)
#                     * ttt - 0.0001831) * ttt -   46.836769) * ttt + oblo
#         xa = ((((-0.0000000560 * ttt + 0.000170663) * ttt - 0.00121197)
#                     * ttt - 2.3814292) * ttt +   10.556403) * ttt

#         zeta = ((((-0.0000003173 * ttt - 0.000005971) * ttt + 0.01801828)
#                     * ttt + 0.2988499) * ttt + 2306.083227) * ttt + 2.650545 # "
#         theta = ((((-0.0000001274 * ttt - 0.000007089) * ttt - 0.04182264)
#                     * ttt - 0.4294934) * ttt + 2004.191903) * ttt
#         z = ((((0.0000002904 * ttt - 0.000028596) * ttt + 0.01826837)
#                     * ttt + 1.0927348) * ttt + 2306.077181) * ttt - 2.650545

#     # convert units to rad
#     psia = psia * arcsec2rad # rad
#     wa = wa * arcsec2rad
#     ea = ea * arcsec2rad
#     xa = xa * arcsec2rad

#     zeta = zeta  * arcsec2rad
#     theta = theta * arcsec2rad
#     z = z     * arcsec2rad

#     #print('pr %11.7f  %11.7f  %11.7fdeg \n' % (zeta*180/math.pi, theta*180/math.pi, z*180/math.pi))

#     if (opt =='80') or (opt == '06'):
#         coszeta = math.cos(zeta)
#         sinzeta = math.sin(zeta)
#         costheta = math.cos(theta)
#         sintheta = math.sin(theta)
#         cosz = math.cos(z)
#         sinz = math.sin(z)

#         # ----------------- form matrix  mod to j2000 -----------------
#         prec = np.zeros((3, 3))
#         prec[0, 0] = coszeta * costheta * cosz - sinzeta * sinz
#         prec[0, 1] = coszeta * costheta * sinz + sinzeta * cosz
#         prec[0, 2] = coszeta * sintheta
#         prec[1, 0] = -sinzeta * costheta * cosz - coszeta * sinz
#         prec[1, 1] = -sinzeta * costheta * sinz + coszeta * cosz
#         prec[1, 2] = -sinzeta * sintheta
#         prec[2, 0] = -sintheta * cosz
#         prec[2, 1] = -sintheta * sinz
#         prec[2, 2] = costheta

#         '''
#         % ----------------- do rotations instead ----------------------
#         %             fprintf(1, 'prec matrix \n')
#         %             prec
#         %             fprintf(1, 'prec rotations z \n')
#         %             p1 = rot3mat(z)
#         %             p2 = rot2mat(-theta)
#         %             p3 = rot3mat(zeta)
#         %             prec1 = p3*p2*p1
#         %
#         %             fprintf(1, 'prec rotations w \n')
#         %             a4 = rot3mat(-xa)
#         %             a5 = rot1mat(wa)
#         %             a6 = rot3mat(psia)
#         %             a7 = rot1mat(-ea)
#         %             prec2 = a7*a6*a5*a4
#     else  #if %(strcmp(opt, '50') ~= 1)
#         %             oblo = oblo * arcsec2rad % " to rad
#         %             a4 = rot3mat(-xa)
#         %             a5 = rot1mat(wa)
#         %             a6 = rot3mat(psia)
#         %             a7 = rot1mat(-oblo)
#         %             prec3 = a7*a6*a5*a4
#         '''
#     return prec, psia, wa, ea, xa

# def iau80in():
#     """this function initializes the nutation matricies needed for reduction
#     calculations.

#     Returns
#     -------
#     iarr : ndarray
#         integers for fk5 1980
#     rarr : ndarray
#         reals for fk5 1980: rad
#     """
#     # 0.0001" to rad
#     convrt = 0.0001 * math.pi / (180*3600.0)

#     # fn = os.path.join("nut80.dat")
#     # fn = np.loadtxt('nut80.dat')

#     dat = np.loadtxt('nut80.dat')
#     iarr = dat[:, 0:5]
#     rarr = dat[:, 5:10] * convrt

#     # tdat = open(fn, "r").readlines()
#     # iarr = np.zeros((106, 5), dtype = int)
#     # rarr = np.zeros((106, 5))
#     # ii = 0
#     # for rec in tdat:
#     #     lnd = rec.strip().replace(" ", ", ").replace(", , , , ", ", ").replace(", , , ", ", ").replace(", , ", ", ")
#     #     lid = [int(xx) for xx in lnd.split(", ")[0:5]]
#     #     iarr[ii, 0:5] = np.array([lid])

#     #     rid = [float(xx)*convrt for xx in lnd.split(", ")[5:10]]
#     #     rarr[ii, 0:5] = np.array([rid])

#     #     ii += 1

#     #print("iau80 float constant is: ", convrt)
#     return iarr, rarr


# def fundarg(ttt: float, opt: str):
#     """this function calulates the delauany variables and planetary values for
#     several theories.

#     Parameters
#     ----------
#     ttt : float
#         julian centuries of tt: centuries
#     opt : str
#         theory: '06' (2006), '02' (2000b), '96' (1996), '80' (1980)

#     Returns
#     -------
#     l : float
#         delauney element
#     l1 : float
#         delauney element
#     f : float
#         delauney element
#     d : float
#         delauney element
#     omega : float
#         delauney element
#     lonmer, lonven, lonear, lonmar, lonjup, lonsat, lonurn, lonnep : float
#         planetary longitudes
#     precrate : float

#     """

#     # ---- determine coefficients for iau 2000 nutation theory ----
#     ttt2 = ttt*ttt
#     ttt3 = ttt2*ttt
#     ttt4 = ttt2*ttt2

#     # ---- iau 2006 theory
#     if opt == '06':
#         # ------ form the delaunay fundamental arguments in deg
#         l = 134.96340251  + (1717915923.2178 *ttt + \
#                     31.8792 *ttt2 + 0.051635 *ttt3 - 0.00024470 *ttt4) / 3600.0
#         l1 = 357.52910918  + (129596581.0481 *ttt - \
#                     0.5532 *ttt2 + 0.000136 *ttt3 - 0.00001149*ttt4)  / 3600.0
#         f = 93.27209062  + (1739527262.8478 *ttt - \
#                     12.7512 *ttt2 - 0.001037 *ttt3 + 0.00000417*ttt4)  / 3600.0
#         d = 297.85019547  + (1602961601.2090 *ttt - \
#                     6.3706 *ttt2 + 0.006593 *ttt3 - 0.00003169*ttt4)  / 3600.0
#         omega = 125.04455501  + (-6962890.5431 *ttt + \
#                     7.4722 *ttt2 + 0.007702 *ttt3 - 0.00005939*ttt4)  / 3600.0

#         # ------ form the planetary arguments in deg
#         lonmer = 252.250905494  + 149472.6746358  *ttt
#         lonven = 181.979800853  +  58517.8156748  *ttt
#         lonear = 100.466448494  +  35999.3728521  *ttt
#         lonmar = 355.433274605  +  19140.299314   *ttt
#         lonjup = 34.351483900  +   3034.90567464 *ttt
#         lonsat = 50.0774713998 +   1222.11379404 *ttt
#         lonurn = 314.055005137  +    428.466998313*ttt
#         lonnep = 304.348665499  +    218.486200208*ttt
#         precrate = 1.39697137214*ttt + 0.0003086*ttt2

#     # ---- iau 2000b theory
#     elif opt == '02':
#         # ------ form the delaunay fundamental arguments in deg
#         l = 134.96340251  + (1717915923.2178 *ttt) / 3600.0
#         l1 = 357.52910918  + (129596581.0481 *ttt) / 3600.0
#         f = 93.27209062  + (1739527262.8478 *ttt) / 3600.0
#         d = 297.85019547  + (1602961601.2090 *ttt) / 3600.0
#         omega = 125.04455501  + ( -6962890.5431 *ttt) / 3600.0

#         # ------ form the planetary arguments in deg
#         lonmer = 0.0
#         lonven = 0.0
#         lonear = 0.0
#         lonmar = 0.0
#         lonjup = 0.0
#         lonsat = 0.0
#         lonurn = 0.0
#         lonnep = 0.0
#         precrate = 0.0

#     # ---- iau 1996 theory
#     elif opt == '96':
#         l = 134.96340251  + (1717915923.2178 *ttt + \
#                     31.8792 *ttt2 + 0.051635 *ttt3 - 0.00024470 *ttt4) / 3600.0
#         l1 = 357.52910918  + (129596581.0481 *ttt - \
#                     0.5532 *ttt2 - 0.000136 *ttt3 - 0.00001149*ttt4)  / 3600.0
#         f = 93.27209062  + (1739527262.8478 *ttt - \
#                     12.7512 *ttt2 + 0.001037 *ttt3 + 0.00000417*ttt4)  / 3600.0
#         d = 297.85019547  + (1602961601.2090 *ttt - \
#                     6.3706 *ttt2 + 0.006593 *ttt3 - 0.00003169*ttt4)  / 3600.0
#         omega = 125.04455501  + ( -6962890.2665 *ttt + \
#                     7.4722 *ttt2 + 0.007702 *ttt3 - 0.00005939*ttt4)  / 3600.0
#         # ------ form the planetary arguments in deg
#         lonmer = 0.0
#         lonven = 181.979800853  +  58517.8156748  *ttt   # deg
#         lonear = 100.466448494  +  35999.3728521  *ttt
#         lonmar = 355.433274605  +  19140.299314   *ttt
#         lonjup = 34.351483900  +   3034.90567464 *ttt
#         lonsat = 50.0774713998 +   1222.11379404 *ttt
#         lonurn = 0.0
#         lonnep = 0.0
#         precrate = 1.39697137214*ttt + 0.0003086*ttt2

#         # ---- iau 1980 theory
#     elif opt == '80':
#         l = ((((0.064) * ttt + 31.310) * ttt
#                 + 1717915922.6330) * ttt) / 3600.0 + 134.96298139
#         l1 = ((((-0.012) * ttt - 0.577) * ttt
#                 + 129596581.2240) * ttt) / 3600.0 + 357.52772333
#         f = ((((0.011) * ttt - 13.257) * ttt
#                 + 1739527263.1370) * ttt) / 3600.0 + 93.27191028
#         d = ((((0.019) * ttt - 6.891) * ttt
#                 + 1602961601.3280) * ttt) / 3600.0 + 297.85036306
#         omega = ((((0.008) * ttt + 7.455) * ttt
#                     - 6962890.5390) * ttt) / 3600.0 + 125.04452222

#         # ------ form the planetary arguments in deg
#         lonmer = 252.3 + 149472.0 *ttt
#         lonven = 179.9 +  58517.8 *ttt   # deg
#         lonear = 98.4 +  35999.4 *ttt
#         lonmar = 353.3 +  19140.3 *ttt
#         lonjup = 32.3 +   3034.9 *ttt
#         lonsat = 48.0 +   1222.1 *ttt
#         lonurn = 0.0
#         lonnep = 0.0
#         precrate = 0.0

#     # ---- convert units to rad
#     l = np.fmod(l, 360.0)     * deg2rad # rad
#     l1 = np.fmod(l1, 360.0)    * deg2rad
#     f = np.fmod(f, 360.0)     * deg2rad
#     d = np.fmod(d, 360.0)     * deg2rad
#     omega = np.fmod(omega, 360.0) * deg2rad

#     lonmer = np.fmod(lonmer, 360.0) * deg2rad  # rad
#     lonven = np.fmod(lonven, 360.0) * deg2rad
#     lonear = np.fmod(lonear, 360.0) * deg2rad
#     lonmar = np.fmod(lonmar, 360.0) * deg2rad
#     lonjup = np.fmod(lonjup, 360.0) * deg2rad
#     lonsat = np.fmod(lonsat, 360.0) * deg2rad
#     lonurn = np.fmod(lonurn, 360.0) * deg2rad
#     lonnep = np.fmod(lonnep, 360.0) * deg2rad
#     precrate = np.fmod(precrate, 360.0) * deg2rad


#     return l, l1, f, d, omega, lonmer, lonven, lonear, lonmar, lonjup, \
#         lonsat, lonurn, lonnep, precrate
        
        
# def nutation(ttt: float, ddpsi: float, ddeps: float):
#     """this function calulates the transformation matrix that accounts for the
#     effects of nutation.

#     Parameters
#     ----------
#     ttt : float
#         julian centuries of tt: centuries
#     ddpsi : float
#         delta psi correction to grcf: rad
#     ddeps : float
#         delta epsilon correction to grcf: rad

#     Returns
#     -------
#     deltapsi : float
#         nutation angle
#     trueeps : float
#         true obliquity of ecliptic
#     meaneps : float
#         mean obliquity of ecliptic
#     omega : float
#         delauney element
#     nut : ndarray
#         transformation matrix for tod
#     """

#     iar80, rar80 = iau80in()  # coeff in deg

#     # ---- determine coefficients for iau 1980 nutation theory ----
#     ttt2 = ttt*ttt
#     ttt3 = ttt2*ttt

#     meaneps = -46.8150 *ttt - 0.00059 *ttt2 + 0.001813 *ttt3 + 84381.448
#     meaneps = math.fmod(meaneps/3600.0, 360.0)
#     meaneps = meaneps * deg2rad

#     l, l1, f, d, omega, _, _, _, _, _, _, _, _, _ = fundarg(ttt, '80')
#     #fprintf(1, 'nut del arg %11.7f  %11.7f  %11.7f  %11.7f  %11.7f  \n', l*180/pi, l1*180/pi, f*180/pi, d*180/pi, omega*180/pi)

#     deltapsi = 0.0
#     deltaeps = 0.0
#     #for i = 106:-1: 1

#     for i in range (105, 0, -1):
#         tempval = iar80[i, 0]*l + iar80[i, 1]*l1 + iar80[i, 2]*f + \
#                     iar80[i, 3]*d + iar80[i, 4]*omega
#         deltapsi = deltapsi + (rar80[i, 0]+rar80[i, 1]*ttt) * math.sin(tempval)
#         deltaeps = deltaeps + (rar80[i, 2]+rar80[i, 3]*ttt) * math.cos(tempval)

#     # --------------- find nutation parameters --------------------
#     deltapsi = math.fmod(deltapsi + ddpsi, 2.0 * math.pi)
#     deltaeps = math.fmod(deltaeps + ddeps, 2.0 * math.pi)
#     trueeps = meaneps + deltaeps

#     #fprintf(1, 'meaneps %11.7f dp  %11.7f de  %11.7f te  %11.7f  ttt  %11.7f \n', meaneps*180/pi, deltapsi*180/pi, deltaeps*180/pi, trueeps*180/pi, ttt)

#     cospsi = math.cos(deltapsi)
#     sinpsi = math.sin(deltapsi)
#     coseps = math.cos(meaneps)
#     sineps = math.sin(meaneps)
#     costrueeps = math.cos(trueeps)
#     sintrueeps = math.sin(trueeps)

#     nut = np.zeros((3, 3))
#     nut[0, 0] = cospsi
#     nut[0, 1] = costrueeps * sinpsi
#     nut[0, 2] = sintrueeps * sinpsi
#     nut[1, 0] = -coseps * sinpsi
#     nut[1, 1] = costrueeps * coseps * cospsi + sintrueeps * sineps
#     nut[1, 2] = sintrueeps * coseps * cospsi - sineps * costrueeps
#     nut[2, 0] = -sineps * sinpsi
#     nut[2, 1] = costrueeps * sineps * cospsi - sintrueeps * coseps
#     nut[2, 2] = sintrueeps * sineps * cospsi + costrueeps * coseps

#     #         fprintf(1, 'nut matrix \n')
#     #         nut
#     #         fprintf(1, 'nut rotations \n')
#     #         n1 = smu.rot1mat(trueeps)
#     #         n2 = smu.rot3mat(deltapsi)
#     #         n3 = smu.rot1mat(-meaneps)
#     #         nut1 = n3*n2*n1

#     return deltapsi, trueeps, meaneps, omega, nut

# def gstime(jdut1: float):
#     """this function finds the greenwich sidereal time (iau-82).

#     Parameters
#     ----------
#     jdut1 : float
#         julian date of ut1: days from 4713 bc

#     Returns
#     -------
#     gst : float
#         greenwich sidreal time: rad
#     """

#     tut1 = (jdut1 - 2451545.0) / 36525.0

#     temp = - 6.2e-6 * tut1 * tut1 * tut1 + 0.093104 * tut1 * tut1  \
#         + (876600.0 * 3600.0 + 8640184.812866) * tut1 + 67310.54841

#     # 360/86400 = 1/240, to deg, to rad
#     temp = np.fmod(temp*deg2rad/240.0, twopi)

#     # ------------------------ check quadrants --------------------
#     if (temp < 0.0):
#         temp = temp + twopi

#     gst = temp

#     return gst

# def sidereal(jdut1: float, deltapsi: float, meaneps: float, omega: float,
#              lod: float, eqeterms: int):
#     """this function calulates the transformation matrix that accounts for the
#     effects of sidereal time. Notice that deltaspi should not be mod'ed to a
#     positive number because it is multiplied rather than used in a
#     trigonometric argument.

#     Parameters
#     ----------
#     jdut1 : float
#         julian days of ut1: days from 4713 bc
#     deltapsi : float
#         nutation angle: rad
#     meaneps : float
#         mean obliquity of the ecliptic: rad
#     omega : float
#         longitude of ascending node of moon: rad
#     lod : float
#         length of day: sec
#     eqeterms : int
#         terms for ast calculation: 0, 2
#     """


#     # ------------------------ find gmst --------------------------
#     gmst = gstime(jdut1)

#     # ------------------------ find mean ast ----------------------
#     # after 1997, kinematic terms apply as well as gemoetric in eqe
#     if (jdut1 > 2450449.5) and (eqeterms > 0):
#         ast = gmst + deltapsi* math.cos(meaneps) \
#             + 0.00264 * arcsec2rad * math.sin(omega) \
#             + 0.000063 * arcsec2rad * math.sin(2.0 *omega)
#     else:
#         ast = gmst + deltapsi* math.cos(meaneps)

#     ast = np.fmod(ast, 2.0*math.pi)
#     thetasa = earthrot * (1.0  - lod/86400.0)
#     omegaearth = thetasa

# #print('st gmst %11.8f ast %11.8f ome  %11.8f \n', gmst*180/math.pi, ast*180/math.pi, omegaearth*180/math.pi)

#     st = np.zeros((3, 3))
#     st[0, 0] = math.cos(ast)
#     st[0, 1] = -math.sin(ast)
#     st[0, 2] = 0.0
#     st[1, 0] = math.sin(ast)
#     st[1, 1] = math.cos(ast)
#     st[1, 2] = 0.0
#     st[2, 0] = 0.0
#     st[2, 1] = 0.0
#     st[2, 2] = 1.0

#     # compute sidereal time rate matrix
#     stdot = np.zeros((3, 3))
#     stdot[0, 0] = -omegaearth * math.sin(ast)
#     stdot[0, 1] = -omegaearth * math.cos(ast)
#     stdot[0, 2] = 0.0
#     stdot[1, 0] = omegaearth * math.cos(ast)
#     stdot[1, 1] = -omegaearth * math.sin(ast)
#     stdot[1, 2] = 0.0
#     stdot[2, 0] = 0.0
#     stdot[2, 1] = 0.0
#     stdot[2, 2] = 0.0

#     return st, stdot

# def polarm(xp: float, yp: float, ttt: float, opt: str):
#     """this function calulates the transformation matrix that accounts for
#     polar motion. both the 1980 and 2000 theories are handled. note that the
#     rotation order is different between 1980 and 2000.

#     Parameters
#     ----------
#     xp : float
#         polar motion coefficient: rad
#     yp : float
#         polar motion coefficient: rad
#     ttt : float, optional
#         julian centuries of tt (00 theory only): centuries
#     opt : str
#         theory: '80' for 1980, else 2000

#     Returns
#     -------
#     pm : ndarray
#         transformation matrix for ecef - pef/tirs
#     """

#     cosxp = math.cos(xp)
#     sinxp = math.sin(xp)
#     cosyp = math.cos(yp)
#     sinyp = math.sin(yp)

#     pm = np.zeros((3, 3))
#     if (opt == "80"):
#         pm[0, 0] = cosxp
#         pm[0, 1] = 0.0
#         pm[0, 2] = -sinxp
#         pm[1, 0] = sinxp * sinyp
#         pm[1, 1] = cosyp
#         pm[1, 2] = cosxp * sinyp
#         pm[2, 0] = sinxp * cosyp
#         pm[2, 1] = -sinyp
#         pm[2, 2] = cosxp * cosyp

#         # a1 = rot2mat(xp)
#         # a2 = rot1mat(yp)
#         # pm = a2*a1
#         # Approximate matrix using small angle approximations
#         #pm(1, 1) = 1.0
#         #pm(2, 1) = 0.0
#         #pm(3, 1) = xp
#         #pm(1, 2) = 0.0
#         #pm(2, 2) = 1.0
#         #pm(3, 2) = -yp
#         #pm(1, 3) = -xp
#         #pm(2, 3) = yp
#         #pm(3, 3) = 1.0
#     else:
#         # approximate sp value in rad
#         sp = -47.0e-6 * ttt * arcsec2rad
#         print('xp %16.14f, %16.14f sp %16.14g \n' % (xp, yp, sp))
#         cossp = math.cos(sp)
#         sinsp = math.sin(sp)

#         #fprintf(1, ' sp  %14.11f mas \n', sp/arcsec2rad)

#         # form the matrix
#         pm[0, 0] = cosxp * cossp
#         pm[0, 1] = -cosyp * sinsp + sinyp * sinxp * cossp
#         pm[0, 2] = -sinyp * sinsp - cosyp * sinxp * cossp
#         pm[1, 0] = cosxp * sinsp
#         pm[1, 1] = cosyp * cossp + sinyp * sinxp * sinsp
#         pm[1, 2] = sinyp * cossp - cosyp * sinxp * sinsp
#         pm[2, 0] = sinxp
#         pm[2, 1] = -sinyp * cosxp
#         pm[2, 2] = cosyp * cosxp

#         # a1 = rot1mat(yp)
#         # a2 = rot2mat(xp)
#         # a3 = rot3mat(-sp)
#         # pm = a3*a2*a1
#     return pm

# def teme2eci(rteme: np.ndarray, vteme: np.ndarray, ateme: np.ndarray,
#              ttt: float, ddpsi: float, ddeps: float):
#     """this function transforms a vector from the true equator mean equinox system,
#     (teme) to the mean equator mean equinox (j2000) system.

#     Parameters
#     ----------
#     rteme : ndarray
#         position vector of date
#         true equator, mean equinox: km
#     vteme : ndarray
#         velocity vector of date
#         true equator, mean equinox: km
#     ateme : ndarray
#         acceleration vector of date
#         true equator, mean equinox: km
#     ttt : float
#         julian centuries of tt: centuries
#     ddpsi : float
#         delta psi correction to gcrf: rad
#     ddeps : float
#         delta eps correction to gcrf: rad

#     Returns
#     -------
#     reci: ndarray
#         position vector eci: km
#     veci: ndarray
#         velocity vector eci: km/s
#     aeci: ndarray
#         acceleration vector eci: km/s^2
#     """
#     prec, _, _, _, _ = precess(ttt, '80')
#     deltapsi, _, meaneps, _, nut = nutation(ttt, ddpsi, ddeps)
#     # ------------------------ find eqeg ----------------------
# # rotate teme through just geometric terms
#     eqeg = deltapsi * np.cos(meaneps)
#     eqeg = np.fmod(eqeg, 2.0 * np.pi)
#     eqe = np.zeros((3, 3))
#     eqe[0, 0] = np.cos(eqeg)
#     eqe[0, 1] = np.sin(eqeg)
#     eqe[0, 2] = 0.0
#     eqe[1, 0] = - np.sin(eqeg)
#     eqe[1, 1] = np.cos(eqeg)
#     eqe[1, 2] = 0.0
#     eqe[2, 0] = 0.0
#     eqe[2, 1] = 0.0
#     eqe[2, 2] = 1.0
#     tm = prec @ nut @ eqe.T
#     reci = tm @ rteme
#     veci = tm @ vteme
#     aeci = tm @ ateme
#     return reci, veci, aeci

# def dspace(d2201=None, d2211=None, d3210=None, d3222=None,
#            d4410=None, d4422=None, d5220=None, d5232=None,
#            d5421=None, d5433=None, dedt=None, del1=None, del2=None,
#            del3=None, didt=None, dmdt=None, dnodt=None, domdt=None,
#            irez=None, argpo=None, argpdot=None, t=None, tc=None,
#            gsto=None, xfact=None, xlamo=None, no=None, atime=None,
#            em=None, argpm=None, inclm=None, xli=None, mm=None,
#            xni=None, nodem=None, nm=None):
#     fasx2 = 0.13130908
#     fasx4 = 2.8843198
#     fasx6 = 0.37448087
#     g22 = 5.7686396
#     g32 = 0.95240898
#     g44 = 1.8014998
#     g52 = 1.050833
#     g54 = 4.4108898
#     rptim = 0.0043752690880113
#     stepp = 720.0
#     stepn = - 720.0
#     step2 = 259200.0
#     # ----------- calculate deep space resonance effects -----------
#     dndt = 0.0
#     theta = math.fmod(gsto + tc * rptim, twopi)
#     em = em + dedt * t
#     inclm = inclm + didt * t
#     argpm = argpm + domdt * t
#     nodem = nodem + dnodt * t
#     mm = mm + dmdt * t
#     #   sgp4fix for negative inclinations
#     #   the following if statement should be commented out
#     #  if (inclm < 0.0)
#     # {
#     #    inclm = -inclm
#     #    argpm = argpm - pi
#     #    nodem = nodem + pi
#     #  }

#     # - update resonances : numerical (euler-maclaurin) integration -
#     # ------------------------- epoch restart ----------------------

#     #   sgp4fix for propagator problems
#     #   the following integration works for negative time steps and periods
#     #   the specific changes are unknown because the original code was so convoluted

#     # sgp4fix take out atime = 0.0 and fix for faster operation
#     ft = 0.0
#     if (irez != 0):
#         # sgp4fix streamline check
#         if ((atime == 0.0) or (t * atime <= 0.0) or (abs(t) < abs(atime))):
#             atime = 0.0
#             xni = no
#             xli = xlamo
#         # sgp4fix move check outside loop
#         if (t >= 0.0):
#             delt = stepp
#         else:
#             delt = stepn
#         iretn = 381
#         iret = 0
#         while (iretn == 381):

#             # ------------------- dot terms calculated -------------
#             # ----------- near - synchronous resonance terms -------
#             if (irez != 2):
#                 xndt = (del1 * math.sin(xli - fasx2)
#                         + del2 * math.sin(2.0 * (xli - fasx4))
#                         + del3 * math.sin(3.0 * (xli - fasx6)))
#                 xldot = xni + xfact
#                 xnddt = (del1 * math.cos(xli - fasx2)
#                          + 2.0 * del2 * math.cos(2.0 * (xli - fasx4))
#                          + 3.0 * del3 * math.cos(3.0 * (xli - fasx6)))
#                 xnddt = xnddt * xldot
#             else:
#                 # --------- near - half-day resonance terms --------
#                 xomi = argpo + argpdot * atime
#                 x2omi = xomi + xomi
#                 x2li = xli + xli
#                 xndt = (d2201 * math.sin(x2omi + xli - g22)
#                         + d2211 * math.sin(xli - g22)
#                         + d3210 * math.sin(xomi + xli - g32)
#                         + d3222 * math.sin(- xomi + xli - g32)
#                         + d4410 * math.sin(x2omi + x2li - g44)
#                         + d4422 * math.sin(x2li - g44)
#                         + d5220 * math.sin(xomi + xli - g52)
#                         + d5232 * math.sin(- xomi + xli - g52)
#                         + d5421 * math.sin(xomi + x2li - g54)
#                         + d5433 * math.sin(- xomi + x2li - g54))
#                 xldot = xni + xfact
#                 xnddt = (d2201 * math.cos(x2omi + xli - g22)
#                          + d2211 * math.cos(xli - g22)
#                          + d3210 * math.cos(xomi + xli - g32)
#                          + d3222 * math.cos(- xomi + xli - g32)
#                          + d5220 * math.cos(xomi + xli - g52)
#                          + d5232 * math.cos(- xomi + xli - g52)
#                          + 2.0 * (d4410 * math.cos(x2omi + x2li - g44)
#                                   + d4422 * math.cos(x2li - g44)
#                                   + d5421 * math.cos(xomi + x2li - g54)
#                                   + d5433 * math.cos(- xomi + x2li - g54)))
#                 xnddt = xnddt * xldot
#             # ----------------------- integrator -------------------
#             # sgp4fix move end checks to end of routine
#             if (abs(t - atime) >= stepp):
#                 iret = 0
#                 iretn = 381
#             else:
#                 ft = t - atime
#                 iretn = 0
#             if (iretn == 381):
#                 xli = xli + xldot * delt + xndt * step2
#                 xni = xni + xndt * delt + xnddt * step2
#                 atime = atime + delt

#         nm = xni + xndt * ft + xnddt * ft * ft * 0.5
#         xl = xli + xldot * ft + xndt * ft * ft * 0.5
#         if (irez != 1):
#             mm = xl - 2.0 * nodem + 2.0 * theta
#             dndt = nm - no
#         else:
#             mm = xl - nodem - argpm + theta
#             dndt = nm - no
#         nm = no + dndt

#     return atime, em, argpm, inclm, xli, mm, xni, nodem, dndt, nm


# def sgp4(satrec=None, tsince=None):
#     # ------------------ set mathematical constants ---------------
#     x2o3 = 2.0 / 3.0
#     # sgp4fix divisor for divide by zero check on inclination
#     # the old check used 1.0 + cos(pi-1.0e-9), but then compared it to
#     # 1.5 e-12, so the threshold was changed to 1.5e-12 for consistancy
#     temp4 = 1.5e-12
#     # sgp4fix identify constants and allow alternate values
#     # no longer needed, pass in through satrec
#     #global tumin mu re xke j2 j3 j4 j3oj2
#     vkmpersec = satrec['re'] * satrec['xke'] / 60.0
#     # --------------------- clear sgp4 error flag -----------------
#     satrec['t'] = tsince
#     satrec['error'] = 0
#     mrt = 0.0
#     # ------- update for secular gravity and atmospheric drag -----
#     xmdf = satrec['mo'] + satrec['mdot'] * satrec['t']
#     argpdf = satrec['argpo'] + satrec['argpdot'] * satrec['t']
#     nodedf = satrec['nodeo'] + satrec['nodedot'] * satrec['t']
#     argpm = argpdf
#     mm = xmdf
#     t2 = satrec['t'] * satrec['t']
#     nodem = nodedf + satrec['nodecf'] * t2
#     tempa = 1.0 - satrec['cc1'] * satrec['t']
#     tempe = satrec['bstar'] * satrec['cc4'] * satrec['t']
#     templ = satrec['t2cof'] * t2
#     if (satrec['isimp'] != 1):
#         delomg = satrec['omgcof'] * satrec['t']
#         delm = satrec['xmcof'] * ((1.0 + satrec['eta'] * math.cos(xmdf)) ** 3
#                                   - satrec['delmo'])
#         temp = delomg + delm
#         mm = xmdf + temp
#         argpm = argpdf - temp
#         t3 = t2 * satrec['t']
#         t4 = t3 * satrec['t']
#         tempa = tempa - satrec['d2'] * t2 - satrec['d3'] * t3 - satrec['d4'] \
#             * t4
#         tempe = tempe + satrec['bstar'] * satrec['cc5'] * (math.sin(mm)
#                                                            - satrec['sinmao'])
#         templ = templ + satrec['t3cof'] * t3 + t4 * (satrec['t4cof']
#                                                      + satrec['t']
#                                                      * satrec['t5cof'])

#     nm = satrec['no']
#     em = satrec['ecco']
#     inclm = satrec['inclo']
#     if (satrec['method'] == 'd'):
#         tc = satrec['t']
#         (satrec['atime'], em, argpm, inclm, satrec['xli'], mm, satrec['xni'],
#          nodem, dndt, nm) = dspace(satrec['d2201'], satrec['d2211'],
#                                    satrec['d3210'], satrec['d3222'],
#                                    satrec['d4410'], satrec['d4422'],
#                                    satrec['d5220'], satrec['d5232'],
#                                    satrec['d5421'], satrec['d5433'],
#                                    satrec['dedt'], satrec['del1'],
#                                    satrec['del2'], satrec['del3'],
#                                    satrec['didt'], satrec['dmdt'],
#                                    satrec['dnodt'], satrec['domdt'],
#                                    satrec['irez'], satrec['argpo'],
#                                    satrec['argpdot'], satrec['t'], tc,
#                                    satrec['gsto'], satrec['xfact'],
#                                    satrec['xlamo'], satrec['no'],
#                                    satrec['atime'], em, argpm, inclm,
#                                    satrec['xli'], mm, satrec['xni'], nodem, nm)

#     if (nm <= 0.0):
#         #       fprintf(1,'# error nm #f\n', nm);
#         satrec['error'] = 2

#     am = (satrec['xke'] / nm) ** x2o3 * tempa * tempa
#     nm = satrec['xke'] / am ** 1.5
#     em = em - tempe
#     # fix tolerance for error recognition
#     if ((em >= 1.0) or (em < - 0.001) or (am < 0.95)):
#         #       fprintf(1,'# error em #f\n', em);
#         satrec['error'] = 1

#     #   sgp4fix change test condition for eccentricity
#     if (em < 1e-06):
#         em = 1e-06

#     mm = mm + satrec['no'] * templ
#     xlm = mm + argpm + nodem
#     emsq = em * em
#     temp = 1.0 - emsq
#     nodem = math.fmod(nodem, twopi)
#     argpm = math.fmod(argpm, twopi)
#     xlm = math.fmod(xlm, twopi)
#     mm = math.fmod(xlm - argpm - nodem, twopi)
#     # ----------------- compute extra mean quantities -------------
#     sinim = math.sin(inclm)
#     cosim = math.cos(inclm)
#     # -------------------- add lunar-solar periodics --------------
#     ep = em
#     xincp = inclm
#     argpp = argpm
#     nodep = nodem
#     mp = mm
#     sinip = sinim
#     cosip = cosim
#     if (satrec['method'] == 'd'):
#         ep, xincp, nodep, argpp, mp \
#             = dpper(satrec['e3'], satrec['ee2'], satrec['peo'], satrec['pgho'],
#                     satrec['pho'], satrec['pinco'], satrec['plo'],
#                     satrec['se2'], satrec['se3'], satrec['sgh2'],
#                     satrec['sgh3'], satrec['sgh4'], satrec['sh2'],
#                     satrec['sh3'], satrec['si2'], satrec['si3'], satrec['sl2'],
#                     satrec['sl3'], satrec['sl4'], satrec['t'], satrec['xgh2'],
#                     satrec['xgh3'], satrec['xgh4'], satrec['xh2'],
#                     satrec['xh3'], satrec['xi2'], satrec['xi3'], satrec['xl2'],
#                     satrec['xl3'], satrec['xl4'], satrec['zmol'],
#                     satrec['zmos'], satrec['inclo'], satrec['init'], ep, xincp,
#                     nodep, argpp, mp, satrec['operationmode'])
#         if (xincp < 0.0):
#             xincp = - xincp
#             nodep = nodep + math.pi
#             argpp = argpp - math.pi
#         if ((ep < 0.0) or (ep > 1.0)):
#             # fprintf(1,'# error ep #f\n', ep);
#             satrec['error'] = 3

#     # -------------------- long period periodics ------------------
#     if (satrec['method'] == 'd'):
#         sinip = math.sin(xincp)
#         cosip = math.cos(xincp)
#         satrec['aycof'] = - 0.5 * satrec['j3oj2'] * sinip
#         # sgp4fix for divide by zero with xinco = 180 deg
#         if (abs(cosip + 1.0) > 1.5e-12):
#             satrec['xlcof'] = (-0.25 * satrec['j3oj2'] * sinip
#                                * (3.0 + 5.0 * cosip) / (1.0 + cosip))
#         else:
#             satrec['xlcof'] = (-0.25 * satrec['j3oj2'] * sinip
#                                * (3.0 + 5.0 * cosip) / temp4)

#     axnl = ep * math.cos(argpp)
#     temp = 1.0 / (am * (1.0 - ep * ep))
#     aynl = ep * math.sin(argpp) + temp * satrec['aycof']
#     xl = mp + argpp + nodep + temp * satrec['xlcof'] * axnl
#     # --------------------- solve kepler's equation ---------------
#     u = math.fmod(xl - nodep, twopi)
#     eo1 = u
#     tem5 = 9999.9
#     ktr = 1
#     #   sgp4fix for kepler iteration
#     #   the following iteration needs better limits on corrections
#     while ((abs(tem5) >= 1e-12) and (ktr <= 10)):

#         sineo1 = math.sin(eo1)
#         coseo1 = math.cos(eo1)
#         tem5 = 1.0 - coseo1 * axnl - sineo1 * aynl
#         tem5 = (u - aynl * coseo1 + axnl * sineo1 - eo1) / tem5
#         if (abs(tem5) >= 0.95):
#             if tem5 > 0.0:
#                 tem5 = 0.95
#             else:
#                 tem5 = - 0.95
#         eo1 = eo1 + tem5
#         ktr = ktr + 1

#     # ------------- short period preliminary quantities -----------
#     ecose = axnl * coseo1 + aynl * sineo1
#     esine = axnl * sineo1 - aynl * coseo1
#     el2 = axnl * axnl + aynl * aynl
#     pl = am * (1.0 - el2)
#     if (pl < 0.0):
#         #       fprintf(1,'# error pl #f\n', pl);
#         satrec['error'] = 4
#         r = np.array([[0],[0],[0]])
#         v = np.array([[0],[0],[0]])
#     else:
#         rl = am * (1.0 - ecose)
#         rdotl = math.sqrt(am) * esine / rl
#         rvdotl = math.sqrt(pl) / rl
#         betal = math.sqrt(1.0 - el2)
#         temp = esine / (1.0 + betal)
#         sinu = am / rl * (sineo1 - aynl - axnl * temp)
#         cosu = am / rl * (coseo1 - axnl + aynl * temp)
#         su = math.atan2(sinu, cosu)
#         sin2u = (cosu + cosu) * sinu
#         cos2u = 1.0 - 2.0 * sinu * sinu
#         temp = 1.0 / pl
#         temp1 = 0.5 * satrec['j2'] * temp
#         temp2 = temp1 * temp
#         # -------------- update for short period periodics ------------
#         if (satrec['method'] == 'd'):
#             cosisq = cosip * cosip
#             satrec['con41'] = 3.0 * cosisq - 1.0
#             satrec['x1mth2'] = 1.0 - cosisq
#             satrec['x7thm1'] = 7.0 * cosisq - 1.0
#         mrt = (rl * (1.0 - 1.5 * temp2 * betal * satrec['con41'])
#                + 0.5 * temp1 * satrec['x1mth2'] * cos2u)
#         su = su - 0.25 * temp2 * satrec['x7thm1'] * sin2u
#         xnode = nodep + 1.5 * temp2 * cosip * sin2u
#         xinc = xincp + 1.5 * temp2 * cosip * sinip * cos2u
#         mvt = rdotl - nm * temp1 * satrec['x1mth2'] * sin2u / satrec['xke']
#         rvdot = (rvdotl + nm * temp1
#                  * (satrec['x1mth2'] * cos2u
#                     + 1.5 * satrec['con41'])
#                  / satrec['xke'])
#         # --------------------- orientation vectors -------------------
#         sinsu = math.sin(su)
#         cossu = math.cos(su)
#         snod = math.sin(xnode)
#         cnod = math.cos(xnode)
#         sini = math.sin(xinc)
#         cosi = math.cos(xinc)
#         xmx = - snod * cosi
#         xmy = cnod * cosi
#         ux = xmx * sinsu + cnod * cossu
#         uy = xmy * sinsu + snod * cossu
#         uz = sini * sinsu
#         vx = xmx * cossu - cnod * sinsu
#         vy = xmy * cossu - snod * sinsu
#         vz = sini * cossu
#         # --------- position and velocity (in km and km/sec) ----------
#         r = np.zeros(3)
#         v = np.zeros(3)
#         r[0] = (mrt * ux) * satrec['re']
#         r[1] = (mrt * uy) * satrec['re']
#         r[2] = (mrt * uz) * satrec['re']
#         v[0] = (mvt * ux + rvdot * vx) * vkmpersec
#         v[1] = (mvt * uy + rvdot * vy) * vkmpersec
#         v[2] = (mvt * uz + rvdot * vz) * vkmpersec

#     # sgp4fix for decaying satellites
#     if (mrt < 1.0):
#         #         printf("# decay condition #11.6f \n", mrt);
#         satrec['error'] = 6

#     return satrec, r, v

# def dpper(e3=None, ee2=None, peo=None, pgho=None, pho=None,
#           pinco=None, plo=None, se2=None, se3=None, sgh2=None,
#           sgh3=None, sgh4=None, sh2=None, sh3=None, si2=None,
#           si3=None, sl2=None, sl3=None, sl4=None, t=None,
#           xgh2=None, xgh3=None, xgh4=None, xh2=None, xh3=None,
#           xi2=None, xi3=None, xl2=None, xl3=None, xl4=None,
#           zmol=None, zmos=None, inclo=None, init=None, ep=None,
#           inclp=None, nodep=None, argpp=None, mp=None, opsmode=None):
#     # change to variable passed in
#     # ---------------------- constants -----------------------------
#     zns = 1.19459e-05
#     zes = 0.01675
#     znl = 0.00015835218
#     zel = 0.0549
#     # --------------- calculate time varying periodics -----------
#     zm = zmos + zns * t
#     # be sure that the initial call has time set to zero
#     if (init == 'y'):
#         zm = zmos

#     zf = zm + 2.0 * zes * math.sin(zm)
#     sinzf = math.sin(zf)
#     f2 = 0.5 * sinzf * sinzf - 0.25
#     f3 = - 0.5 * sinzf * math.cos(zf)
#     ses = se2 * f2 + se3 * f3
#     sis = si2 * f2 + si3 * f3
#     sls = sl2 * f2 + sl3 * f3 + sl4 * sinzf
#     sghs = sgh2 * f2 + sgh3 * f3 + sgh4 * sinzf
#     shs = sh2 * f2 + sh3 * f3
#     zm = zmol + znl * t
#     if (init == 'y'):
#         zm = zmol

#     zf = zm + 2.0 * zel * math.sin(zm)
#     sinzf = math.sin(zf)
#     f2 = 0.5 * sinzf * sinzf - 0.25
#     f3 = - 0.5 * sinzf * math.cos(zf)
#     sel = ee2 * f2 + e3 * f3
#     sil = xi2 * f2 + xi3 * f3
#     sll = xl2 * f2 + xl3 * f3 + xl4 * sinzf
#     sghl = xgh2 * f2 + xgh3 * f3 + xgh4 * sinzf
#     shll = xh2 * f2 + xh3 * f3
#     pe = ses + sel
#     pinc = sis + sil
#     pl = sls + sll
#     pgh = sghs + sghl
#     ph = shs + shll
#     if (init == 'n'):
#         #  0.2 rad = 11.45916 deg
#         pe = pe - peo
#         pinc = pinc - pinco
#         pl = pl - plo
#         pgh = pgh - pgho
#         ph = ph - pho
#         inclp = inclp + pinc
#         ep = ep + pe
#         sinip = math.sin(inclp)
#         cosip = math.cos(inclp)
#         # ----------------- apply periodics directly ------------
#         #  sgp4fix for lyddane choice
#         #  strn3 used original inclination - this is technically feasible
#         #  gsfc used perturbed inclination - also technically feasible
#         #  probably best to readjust the 0.2 limit value and limit discontinuity
#         #  use next line for original strn3 approach and original inclination
#         #  if (inclo >= 0.2)
#         #  use next line for gsfc version and perturbed inclination
#         if (inclp >= 0.2):
#             ph = ph / sinip
#             pgh = pgh - cosip * ph
#             argpp = argpp + pgh
#             nodep = nodep + ph
#             mp = mp + pl
#         else:
#             # ---- apply periodics with lyddane modification ----
#             sinop = math.sin(nodep)
#             cosop = math.cos(nodep)
#             alfdp = sinip * sinop
#             betdp = sinip * cosop
#             dalf = ph * cosop + pinc * cosip * sinop
#             dbet = - ph * sinop + pinc * cosip * cosop
#             alfdp = alfdp + dalf
#             betdp = betdp + dbet
#             nodep = math.fmod(nodep, twopi)
#             # sgp4fix for afspc written intrinsic functions
#             # nodep used without a trigonometric function ahead
#             if ((nodep < 0.0) and (opsmode == 'a')):
#                 nodep = nodep + twopi
#             xls = mp + argpp + cosip * nodep
#             dls = pl + pgh - pinc * nodep * sinip
#             xls = xls + dls
#             xnoh = nodep
#             nodep = math.atan2(alfdp, betdp)
#             # sgp4fix for afspc written intrinsic functions
#             # nodep used without a trigonometric function ahead
#             if ((nodep < 0.0) and (opsmode == 'a')):
#                 nodep = nodep + twopi
#             if (abs(xnoh - nodep) > math.pi):
#                 if (nodep < xnoh):
#                     nodep = nodep + twopi
#                 else:
#                     nodep = nodep - twopi
#             mp = mp + pl
#             argpp = xls - mp - cosip * nodep

#     return ep, inclp, nodep, argpp, mp


# def dscom (epoch, ep, argpp, tc, inclp, nodep, np):

#     # -------------------------- constants -------------------------
#     zes     =  0.01675;
#     zel     =  0.05490;
#     c1ss    =  2.9864797e-6;
#     c1l     =  4.7968065e-7;
#     zsinis  =  0.39785416;
#     zcosis  =  0.91744867;
#     zcosgs  =  0.1945905;
#     zsings  = -0.98088458;

#     # --------------------- local variables ------------------------
#     nm     = np;
#     em     = ep;
#     snodm  = math.sin(nodep);
#     cnodm  = math.cos(nodep);
#     sinomm = math.sin(argpp);
#     cosomm = math.cos(argpp);
#     sinim  = math.sin(inclp);
#     cosim  = math.cos(inclp);
#     emsq   = em * em;
#     betasq = 1.0 - emsq;
#     rtemsq = math.sqrt(betasq);

#     # ----------------- initialize lunar solar terms ---------------
#     peo    = 0.0;
#     pinco  = 0.0;
#     plo    = 0.0;
#     pgho   = 0.0;
#     pho    = 0.0;
#     day    = epoch + 18261.5 + tc / 1440.0;
#     xnodce = math.fmod(4.5236020 - 9.2422029e-4 * day, twopi);
#     stem   = math.sin(xnodce);
#     ctem   = math.cos(xnodce);
#     zcosil = 0.91375164 - 0.03568096 * ctem;
#     zsinil = math.sqrt(1.0 - zcosil * zcosil);
#     zsinhl = 0.089683511 * stem / zsinil;
#     zcoshl = math.sqrt(1.0 - zsinhl * zsinhl);
#     gam    = 5.8351514 + 0.0019443680 * day;
#     zx     = 0.39785416 * stem / zsinil;
#     zy     = zcoshl * ctem + 0.91744867 * zsinhl * stem;
#     zx     = math.atan2(zx, zy);
#     zx     = gam + zx - xnodce;
#     zcosgl = math.cos(zx);
#     zsingl = math.sin(zx);

#     # ------------------------- do solar terms ---------------------
#     zcosg = zcosgs;
#     zsing = zsings;
#     zcosi = zcosis;
#     zsini = zsinis;
#     zcosh = cnodm;
#     zsinh = snodm;
#     cc    = c1ss;
#     xnoi  = 1.0 / nm;

#     for lsflg in range (2):
#         a1  =   zcosg * zcosh + zsing * zcosi * zsinh;
#         a3  =  -zsing * zcosh + zcosg * zcosi * zsinh;
#         a7  =  -zcosg * zsinh + zsing * zcosi * zcosh;
#         a8  =   zsing * zsini;
#         a9  =   zsing * zsinh + zcosg * zcosi * zcosh;
#         a10 =   zcosg * zsini;
#         a2  =   cosim * a7 + sinim * a8;
#         a4  =   cosim * a9 + sinim * a10;
#         a5  =  -sinim * a7 + cosim * a8;
#         a6  =  -sinim * a9 + cosim * a10;

#         x1  =  a1 * cosomm + a2 * sinomm;
#         x2  =  a3 * cosomm + a4 * sinomm;
#         x3  = -a1 * sinomm + a2 * cosomm;
#         x4  = -a3 * sinomm + a4 * cosomm;
#         x5  =  a5 * sinomm;
#         x6  =  a6 * sinomm;
#         x7  =  a5 * cosomm;
#         x8  =  a6 * cosomm;

#         z31 = 12.0 * x1 * x1 - 3.0 * x3 * x3;
#         z32 = 24.0 * x1 * x2 - 6.0 * x3 * x4;
#         z33 = 12.0 * x2 * x2 - 3.0 * x4 * x4;
#         z1  =  3.0 *  (a1 * a1 + a2 * a2) + z31 * emsq;
#         z2  =  6.0 *  (a1 * a3 + a2 * a4) + z32 * emsq;
#         z3  =  3.0 *  (a3 * a3 + a4 * a4) + z33 * emsq;
#         z11 = -6.0 * a1 * a5 + emsq *  (-24.0 * x1 * x7-6.0 * x3 * x5);
#         z12 = -6.0 *  (a1 * a6 + a3 * a5) + emsq * \
#             (-24.0 * (x2 * x7 + x1 * x8) - 6.0 * (x3 * x6 + x4 * x5));
#         z13 = -6.0 * a3 * a6 + emsq * (-24.0 * x2 * x8 - 6.0 * x4 * x6);
#         z21 =  6.0 * a2 * a5 + emsq * (24.0 * x1 * x5 - 6.0 * x3 * x7);
#         z22 =  6.0 *  (a4 * a5 + a2 * a6) + emsq * \
#             (24.0 * (x2 * x5 + x1 * x6) - 6.0 * (x4 * x7 + x3 * x8));
#         z23 =  6.0 * a4 * a6 + emsq * (24.0 * x2 * x6 - 6.0 * x4 * x8);
#         z1  = z1 + z1 + betasq * z31;
#         z2  = z2 + z2 + betasq * z32;
#         z3  = z3 + z3 + betasq * z33;
#         s3  = cc * xnoi;
#         s2  = -0.5 * s3 / rtemsq;
#         s4  = s3 * rtemsq;
#         s1  = -15.0 * em * s4;
#         s5  = x1 * x3 + x2 * x4;
#         s6  = x2 * x3 + x1 * x4;
#         s7  = x2 * x4 - x1 * x3;

#         # ----------------------- do lunar terms -------------------
#         if (lsflg == 0):
#             ss1   = s1;
#             ss2   = s2;
#             ss3   = s3;
#             ss4   = s4;
#             ss5   = s5;
#             ss6   = s6;
#             ss7   = s7;
#             sz1   = z1;
#             sz2   = z2;
#             sz3   = z3;
#             sz11  = z11;
#             sz12  = z12;
#             sz13  = z13;
#             sz21  = z21;
#             sz22  = z22;
#             sz23  = z23;
#             sz31  = z31;
#             sz32  = z32;
#             sz33  = z33;
#             zcosg = zcosgl;
#             zsing = zsingl;
#             zcosi = zcosil;
#             zsini = zsinil;
#             zcosh = zcoshl * cnodm + zsinhl * snodm;
#             zsinh = snodm * zcoshl - cnodm * zsinhl;
#             cc    = c1l;

#     zmol = math.fmod(4.7199672 + 0.22997150  * day - gam, twopi);
#     zmos = math.fmod(6.2565837 + 0.017201977 * day, twopi);

#     # ------------------------ do solar terms ----------------------
#     se2  =   2.0 * ss1 * ss6;
#     se3  =   2.0 * ss1 * ss7;
#     si2  =   2.0 * ss2 * sz12;
#     si3  =   2.0 * ss2 * (sz13 - sz11);
#     sl2  =  -2.0 * ss3 * sz2;
#     sl3  =  -2.0 * ss3 * (sz3 - sz1);
#     sl4  =  -2.0 * ss3 * (-21.0 - 9.0 * emsq) * zes;
#     sgh2 =   2.0 * ss4 * sz32;
#     sgh3 =   2.0 * ss4 * (sz33 - sz31);
#     sgh4 = -18.0 * ss4 * zes;
#     sh2  =  -2.0 * ss2 * sz22;
#     sh3  =  -2.0 * ss2 * (sz23 - sz21);

#     # ------------------------ do lunar terms ----------------------
#     ee2  =   2.0 * s1 * s6;
#     e3   =   2.0 * s1 * s7;
#     xi2  =   2.0 * s2 * z12;
#     xi3  =   2.0 * s2 * (z13 - z11);
#     xl2  =  -2.0 * s3 * z2;
#     xl3  =  -2.0 * s3 * (z3 - z1);
#     xl4  =  -2.0 * s3 * (-21.0 - 9.0 * emsq) * zel;
#     xgh2 =   2.0 * s4 * z32;
#     xgh3 =   2.0 * s4 * (z33 - z31);
#     xgh4 = -18.0 * s4 * zel;
#     xh2  =  -2.0 * s2 * z22;
#     xh3  =  -2.0 * s2 * (z23 - z21);

#     return sinim,cosim,sinomm,cosomm,snodm,cnodm,day,e3,ee2,em,emsq,gam,\
#             peo,pgho,pho,pinco,plo,rtemsq,se2,se3,sgh2,sgh3,sgh4,sh2,sh3,si2,\
#             si3,sl2,sl3,sl4,s1,s2,s3,s4,s5,s6,s7,ss1,ss2,ss3,ss4,ss5,ss6,ss7,\
#             sz1,sz2,sz3,sz11,sz12,sz13,sz21,sz22,sz23,sz31,sz32,sz33,xgh2,xgh3,\
#             xgh4,xh2,xh3,xi2,xi3,xl2,xl3,xl4,nm,z1,z2,z3,z11,z12,z13,z21,z22,\
#             z23,z31,z32,z33,zmol,zmos

# def dsinit(xke=None, cosim=None, emsq=None, argpo=None, s1=None, s2=None,
#            s3=None, s4=None, s5=None, sinim=None, ss1=None, ss2=None,
#            ss3=None, ss4=None, ss5=None, sz1=None, sz3=None, sz11=None,
#            sz13=None, sz21=None, sz23=None, sz31=None, sz33=None, t=None,
#            tc=None, gsto=None, mo=None, mdot=None, no=None, nodeo=None,
#            nodedot=None, xpidot=None, z1=None, z3=None, z11=None, z13=None,
#            z21=None, z23=None, z31=None, z33=None, em=None, argpm=None,
#            inclm=None, mm=None, nm=None, nodem=None, ecco=None, eccsq=None):

#     # --------------------- local variables ------------------------
#     aonv = 0.0
#     q22 = 1.7891679e-06
#     q31 = 2.1460748e-06
#     q33 = 2.2123015e-07
#     root22 = 1.7891679e-06
#     root44 = 7.3636953e-09
#     root54 = 2.1765803e-09
#     rptim = 0.0043752690880113
#     root32 = 3.7393792e-07
#     root52 = 1.1428639e-07
#     x2o3 = 2.0 / 3.0
#     znl = 0.00015835218
#     zns = 1.19459e-05
#     # sgp4fix identify constants and allow alternate values
#     # sgp4fix no longer needed, pass xke in
#     # global tumin mu re xke j2 j3 j4 j3oj2

#     # -------------------- deep space initialization ------------
#     irez = 0
#     if ((nm < 0.0052359877) and (nm > 0.0034906585)):
#         irez = 1

#     if ((nm >= 0.00826) and (nm <= 0.00924) and (em >= 0.5)):
#         irez = 2

#     d2201 = 0
#     d2211 = 0
#     d3210 = 0
#     d3222 = 0
#     d4410 = 0
#     d4422 = 0
#     d5220 = 0
#     d5232 = 0
#     d5421 = 0
#     d5433 = 0
#     del1 = 0
#     del2 = 0
#     del3 = 0
#     atime = 0
#     xfact = 0
#     xlamo = 0
#     xli = 0
#     xni = 0
#     # ------------------------ do solar terms -------------------
#     ses = ss1 * zns * ss5
#     sis = ss2 * zns * (sz11 + sz13)
#     sls = - zns * ss3 * (sz1 + sz3 - 14.0 - 6.0 * emsq)
#     sghs = ss4 * zns * (sz31 + sz33 - 6.0)
#     shs = - zns * ss2 * (sz21 + sz23)
#     # sgp4fix for 180 deg incl
#     if ((inclm < 0.052359877) or (inclm > math.pi - 0.052359877)):
#         shs = 0.0

#     if (sinim != 0.0):
#         shs = shs / sinim

#     sgs = sghs - cosim * shs
#     # ------------------------- do lunar terms ------------------
#     dedt = ses + s1 * znl * s5
#     didt = sis + s2 * znl * (z11 + z13)
#     dmdt = sls - znl * s3 * (z1 + z3 - 14.0 - 6.0 * emsq)
#     sghl = s4 * znl * (z31 + z33 - 6.0)
#     shll = - znl * s2 * (z21 + z23)
#     # sgp4fix for 180 deg incl
#     if ((inclm < 0.052359877) or (inclm > math.pi - 0.052359877)):
#         shll = 0.0

#     domdt = sgs + sghl
#     dnodt = shs
#     if (sinim != 0.0):
#         domdt = domdt - cosim / sinim * shll
#         dnodt = dnodt + shll / sinim

#     # ----------- calculate deep space resonance effects --------
#     dndt = 0.0
#     theta = math.fmod(gsto + tc * rptim, twopi)
#     em = em + dedt * t
#     inclm = inclm + didt * t
#     argpm = argpm + domdt * t
#     nodem = nodem + dnodt * t
#     mm = mm + dmdt * t
#     #   sgp4fix for negative inclinations
#     #   the following if statement should be commented out
#     # if (inclm < 0.0)
#     #  {
#     #    inclm  = -inclm;
#     #    argpm  = argpm - pi;
#     #    nodem = nodem + pi;
#     #  }

#     # - update resonances : numerical (euler-maclaurin) integration -
#     # ------------------------- epoch restart ----------------------
#     #   sgp4fix for propagator problems
#     #   the following integration works for negative time steps and periods
#     #   the specific changes are unknown because the original code was so convoluted

#     # -------------- initialize the resonance terms -------------
#     if (irez != 0):
#         aonv = (nm / xke) ** x2o3
#         # ---------- geopotential resonance for 12 hour orbits ------
#         if (irez == 2):
#             cosisq = cosim * cosim
#             emo = em
#             em = ecco
#             emsqo = emsq
#             emsq = eccsq
#             eoc = em * emsq
#             g201 = - 0.306 - (em - 0.64) * 0.44
#             if (em <= 0.65):
#                 g211 = 3.616 - 13.247 * em + 16.29 * emsq
#                 g310 = - 19.302 + 117.39 * em - 228.419 * emsq + 156.591 * eoc
#                 g322 = - 18.9068 + 109.7927 * em - 214.6334 * emsq + 146.5816 * eoc
#                 g410 = - 41.122 + 242.694 * em - 471.094 * emsq + 313.953 * eoc
#                 g422 = - 146.407 + 841.88 * em - 1629.014 * emsq + 1083.435 * eoc
#                 g520 = - 532.114 + 3017.977 * em - 5740.032 * emsq + 3708.276 * eoc
#             else:
#                 g211 = - 72.099 + 331.819 * em - 508.738 * emsq + 266.724 * eoc
#                 g310 = - 346.844 + 1582.851 * em - 2415.925 * emsq + 1246.113 * eoc
#                 g322 = - 342.585 + 1554.908 * em - 2366.899 * emsq + 1215.972 * eoc
#                 g410 = - 1052.797 + 4758.686 * em - 7193.992 * emsq + 3651.957 * eoc
#                 g422 = - 3581.69 + 16178.11 * em - 24462.77 * emsq + 12422.52 * eoc
#                 if (em > 0.715):
#                     g520 = - 5149.66 + 29936.92 * em - 54087.36 * emsq + 31324.56 * eoc
#                 else:
#                     g520 = 1464.74 - 4664.75 * em + 3763.64 * emsq
#             if (em < 0.7):
#                 g533 = - 919.2277 + 4988.61 * em - 9064.77 * emsq + 5542.21 * eoc
#                 g521 = - 822.71072 + 4568.6173 * em - 8491.4146 * emsq + 5337.524 * eoc
#                 g532 = - 853.666 + 4690.25 * em - 8624.77 * emsq + 5341.4 * eoc
#             else:
#                 g533 = - 37995.78 + 161616.52 * em - 229838.2 * emsq + 109377.94 * eoc
#                 g521 = - 51752.104 + 218913.95 * em - 309468.16 * emsq + 146349.42 * eoc
#                 g532 = - 40023.88 + 170470.89 * em - 242699.48 * emsq + 115605.82 * eoc
#             sini2 = sinim * sinim
#             f220 = 0.75 * (1.0 + 2.0 * cosim + cosisq)
#             f221 = 1.5 * sini2
#             f321 = 1.875 * sinim * (1.0 - 2.0 * cosim - 3.0 * cosisq)
#             f322 = - 1.875 * sinim * (1.0 + 2.0 * cosim - 3.0 * cosisq)
#             f441 = 35.0 * sini2 * f220
#             f442 = 39.375 * sini2 * sini2
#             f522 = 9.84375 * sinim * (sini2 * (1.0 - 2.0 * cosim - 5.0 * cosisq) + 0.33333333 * (- 2.0 + 4.0 * cosim + 6.0 * cosisq))
#             f523 = sinim * (4.92187512 * sini2 * (- 2.0 - 4.0 * cosim + 10.0 * cosisq) + 6.56250012 * (1.0 + 2.0 * cosim - 3.0 * cosisq))
#             f542 = 29.53125 * sinim * (2.0 - 8.0 * cosim + cosisq * (- 12.0 + 8.0 * cosim + 10.0 * cosisq))
#             f543 = 29.53125 * sinim * (- 2.0 - 8.0 * cosim + cosisq * (12.0 + 8.0 * cosim - 10.0 * cosisq))
#             xno2 = nm * nm
#             ainv2 = aonv * aonv
#             temp1 = 3.0 * xno2 * ainv2
#             temp = temp1 * root22
#             d2201 = temp * f220 * g201
#             d2211 = temp * f221 * g211
#             temp1 = temp1 * aonv
#             temp = temp1 * root32
#             d3210 = temp * f321 * g310
#             d3222 = temp * f322 * g322
#             temp1 = temp1 * aonv
#             temp = 2.0 * temp1 * root44
#             d4410 = temp * f441 * g410
#             d4422 = temp * f442 * g422
#             temp1 = temp1 * aonv
#             temp = temp1 * root52
#             d5220 = temp * f522 * g520
#             d5232 = temp * f523 * g532
#             temp = 2.0 * temp1 * root54
#             d5421 = temp * f542 * g521
#             d5433 = temp * f543 * g533
#             xlamo = math.fmod(mo + nodeo + nodeo - theta - theta, twopi)
#             xfact = mdot + dmdt + 2.0 * (nodedot + dnodt - rptim) - no
#             em = emo
#             emsq = emsqo
#         # ---------------- synchronous resonance terms --------------
#         if (irez == 1):
#             g200 = 1.0 + emsq * (- 2.5 + 0.8125 * emsq)
#             g310 = 1.0 + 2.0 * emsq
#             g300 = 1.0 + emsq * (- 6.0 + 6.60937 * emsq)
#             f220 = 0.75 * (1.0 + cosim) * (1.0 + cosim)
#             f311 = 0.9375 * sinim * sinim * (1.0 + 3.0 * cosim) - 0.75 * (1.0 + cosim)
#             f330 = 1.0 + cosim
#             f330 = 1.875 * f330 * f330 * f330
#             del1 = 3.0 * nm * nm * aonv * aonv
#             del2 = 2.0 * del1 * f220 * g200 * q22
#             del3 = 3.0 * del1 * f330 * g300 * q33 * aonv
#             del1 = del1 * f311 * g310 * q31 * aonv
#             xlamo = math.fmod(mo + nodeo + argpo - theta, twopi)
#             xfact = mdot + xpidot - rptim + dmdt + domdt + dnodt - no
#         # ------------ for sgp4, initialize the integrator ----------
#         xli = xlamo
#         xni = no
#         atime = 0.0
#         nm = no + dndt


#     return em, argpm, inclm, mm, nm, nodem, irez, atime, d2201, d2211, d3210,\
#            d3222, d4410, d4422, d5220, d5232, d5421, d5433, dedt, didt, dmdt,\
#            dndt, dnodt, domdt, del1, del2, del3, xfact, xlamo, xli, xni
           
# def gstime(jdut1: float):
#     """this function finds the greenwich sidereal time (iau-82).

#     Parameters
#     ----------
#     jdut1 : float
#         julian date of ut1: days from 4713 bc

#     Returns
#     -------
#     gst : float
#         greenwich sidreal time: rad
#     """

#     tut1 = (jdut1 - 2451545.0) / 36525.0

#     temp = - 6.2e-6 * tut1 * tut1 * tut1 + 0.093104 * tut1 * tut1  \
#         + (876600.0 * 3600.0 + 8640184.812866) * tut1 + 67310.54841

#     # 360/86400 = 1/240, to deg, to rad
#     temp = np.fmod(temp*deg2rad/240.0, twopi)

#     # ------------------------ check quadrants --------------------
#     if (temp < 0.0):
#         temp = temp + twopi

#     gst = temp

#     return gst

# def initl(xke=None, j2=None, ecco=None, epoch=None, inclo=None, no_kozai=None,
#           opsmode=None):
#     # -------------------- wgs-72 earth constants -----------------
#     # sgp4fix identify constants and allow alternate values
#     # global tumin mu re xke j2 j3 j4 j3oj2
#     x2o3 = 2.0 / 3.0
#     #   global opsmode

#     # ------------- calculate auxillary epoch quantities ----------
#     eccsq = ecco * ecco
#     omeosq = 1.0 - eccsq
#     rteosq = math.sqrt(omeosq)
#     cosio = math.cos(inclo)
#     cosio2 = cosio * cosio
#     # ------------------ un-kozai the mean motion -----------------
#     ak = (xke / no_kozai) ** x2o3
#     d1 = 0.75 * j2 * (3.0 * cosio2 - 1.0) / (rteosq * omeosq)
#     del_ = d1 / (ak * ak)
#     adel = ak * (1.0 - del_ * del_ - del_
#                  * (1.0 / 3.0 + 134.0 * del_ * del_ / 81.0))
#     del_ = d1 / (adel * adel)
#     no_unkozai = no_kozai / (1.0 + del_)
#     ao = (xke / no_unkozai) ** x2o3
#     sinio = math.sin(inclo)
#     po = ao * omeosq
#     con42 = 1.0 - 5.0 * cosio2
#     con41 = - con42 - cosio2 - cosio2
#     ainv = 1.0 / ao
#     einv = 1.0 / ecco
#     posq = po * po
#     rp = ao * (1.0 - ecco)
#     method = 'n'
#     # sgp4fix modern approach to finding sidereal time
#     if (opsmode != 'a'):
#         gsto = gstime(epoch + 2433281.5)
#     else:
#         # sgp4fix use old way of finding gst
#         # count integer number of days from 0 jan 1970
#         ts70 = epoch - 7305.0
#         ids70 = int(np.floor(ts70 + 1e-08))
#         tfrac = ts70 - ids70
#         # find greenwich location at epoch
#         c1 = 0.017202791694070362
#         thgr70 = 1.7321343856509375
#         fk5r = 5.075514194322695e-15
#         c1p2p = c1 + twopi
#         gsto = math.fmod(thgr70 + c1 * ids70 + c1p2p * tfrac
#                        + ts70 * ts70 * fk5r, twopi)

#     if (gsto < 0.0):
#         gsto = gsto + twopi

#     return method, ainv, ao, con41, con42, cosio, cosio2, eccsq, omeosq, posq,\
#         rp, rteosq, sinio, gsto, no_unkozai


# def getgravc(whichconst=None):
#   """this function gets Earth gravitional constants for a propagator.
#   note that mu is identified to facilitiate comparisons with newer models.

#   Parameters
#   ----------
#   whichconst : str
#       which set of constants to use: 'wgs721', 'wgs72', 'wgs84', 'egm08'

#   Returns
#   -------
#   gravc : Dict[str, float]
#       gravitional constants dictionary
#               mu - earth gravitational parameter: km^3/s^2
#               re - radius of the earth: km
#               j2, j3, j4 - un-normalized zonal harmonic values
#               j3oj2 - j3 divided by j2
#               xke - reciprocal of tumin
#               tumin - reciprocal of xke (minutes in one time unit)


#   """
#   #global tumin mu re xke j2 j3 j4 j3oj2
#   gravc = {}
#   if 'wgs721' == whichconst:
#       # -- wgs-72 low precision str#3 constants --

#     mu = 398600.79964
#     re = 6378.135 # radius of earth in km
#     j2 = 0.001082616
#     j3 = - 2.53881e-06
#     j4 = - 1.65597e-06
#     j3oj2 = j3 / j2
#     xke = 0.0743669161
#     tumin = 1.0 / xke

#     gravc = {
#       'mu': mu,
#       're': re,
#       'j2': j2,
#       'j3': j3,
#       'j4': j4,
#       'j3oj2': j3oj2,
#       'xke': xke,
#       'tumin': tumin
#     }

#   elif 'wgs72' == whichconst:
#     # ------------ wgs-72 constants ------------
#     mu = 398600.8
#     re = 6378.135
#     j2 = 0.001082616
#     j3 = - 2.53881e-06
#     j4 = - 1.65597e-06
#     j3oj2 = (j3 / j2)
#     xke = 60.0 / math.sqrt(re**3 / mu)
#     tumin = 1.0 / xke

#     gravc = {
#       'mu': mu,
#       're': re,
#       'j2': j2,
#       'j3': j3,
#       'j4': j4,
#       'j3oj2': j3oj2,
#       'xke': xke,
#       'tumin': tumin
#     }

#   elif 'wgs84' == whichconst:
#     # ------------ wgs-84 constants ------------

#     mu = 398600.5
#     re = 6378.137
#     j2 = 0.00108262998905
#     j3 = - 2.53215306e-06
#     j4 = - 1.61098761e-06
#     j3oj2 = j3 / j2
#     xke = 60.0 / math.sqrt(re**3 / mu)
#     tumin = 1.0 / xke

#     gravc = {
#       'mu': mu,
#       're': re,
#       'j2': j2,
#       'j3': j3,
#       'j4': j4,
#       'j3oj2': j3oj2,
#       'xke': xke,
#       'tumin': tumin
#     }

#   elif 'egm08' == whichconst:
#     # ------------ egm-08 constants ------------
#     mu = 398600.4415
#     re = 6378.1363
#     j2 = 0.00108262617
#     j3 = - 2.53241052e-06
#     j4 = - 1.6198976e-06
#     j3oj2 = j3 / j2
#     xke = 60.0 / math.sqrt(re**3 / mu)
#     tumin = 1.0 / xke

#     gravc = {
#       'mu': mu,
#       're': re,
#       'j2': j2,
#       'j3': j3,
#       'j4': j4,
#       'j3oj2': j3oj2,
#       'xke': xke,
#       'tumin': tumin
#     }

#   else:
#       print('unknown gravity option (%d)\n' % (whichconst))


#   return gravc

# def sgp4init(whichconst=None, opsmode=None, satrec=None, epoch=None,
#              xbstar=None, xndot=None, xnddot=None, xecco=None,
#              xargpo=None, xinclo=None, xmo=None, xno_kozai=None, xnodeo=None):
#     # ----------- set all near earth variables to zero ------------
#     satrec['isimp'] = 0
#     satrec['method'] = 'n'
#     satrec['aycof'] = 0.0
#     satrec['con41'] = 0.0
#     satrec['cc1'] = 0.0
#     satrec['cc4'] = 0.0
#     satrec['cc5'] = 0.0
#     satrec['d2'] = 0.0
#     satrec['d3'] = 0.0
#     satrec['d4'] = 0.0
#     satrec['delmo'] = 0.0
#     satrec['eta'] = 0.0
#     satrec['argpdot'] = 0.0
#     satrec['omgcof'] = 0.0
#     satrec['sinmao'] = 0.0
#     satrec['t'] = 0.0
#     satrec['t2cof'] = 0.0
#     satrec['t3cof'] = 0.0
#     satrec['t4cof'] = 0.0
#     satrec['t5cof'] = 0.0
#     satrec['x1mth2'] = 0.0
#     satrec['x7thm1'] = 0.0
#     satrec['mdot'] = 0.0
#     satrec['nodedot'] = 0.0
#     satrec['xlcof'] = 0.0
#     satrec['xmcof'] = 0.0
#     satrec['nodecf'] = 0.0
#     # ----------- set all deep space variables to zero ------------
#     satrec['irez'] = 0
#     satrec['d2201'] = 0.0
#     satrec['d2211'] = 0.0
#     satrec['d3210'] = 0.0
#     satrec['d3222'] = 0.0
#     satrec['d4410'] = 0.0
#     satrec['d4422'] = 0.0
#     satrec['d5220'] = 0.0
#     satrec['d5232'] = 0.0
#     satrec['d5421'] = 0.0
#     satrec['d5433'] = 0.0
#     satrec['dedt'] = 0.0
#     satrec['del1'] = 0.0
#     satrec['del2'] = 0.0
#     satrec['del3'] = 0.0
#     satrec['didt'] = 0.0
#     satrec['dmdt'] = 0.0
#     satrec['dnodt'] = 0.0
#     satrec['domdt'] = 0.0
#     satrec['e3'] = 0.0
#     satrec['ee2'] = 0.0
#     satrec['peo'] = 0.0
#     satrec['pgho'] = 0.0
#     satrec['pho'] = 0.0
#     satrec['pinco'] = 0.0
#     satrec['plo'] = 0.0
#     satrec['se2'] = 0.0
#     satrec['se3'] = 0.0
#     satrec['sgh2'] = 0.0
#     satrec['sgh3'] = 0.0
#     satrec['sgh4'] = 0.0
#     satrec['sh2'] = 0.0
#     satrec['sh3'] = 0.0
#     satrec['si2'] = 0.0
#     satrec['si3'] = 0.0
#     satrec['sl2'] = 0.0
#     satrec['sl3'] = 0.0
#     satrec['sl4'] = 0.0
#     satrec['gsto'] = 0.0
#     satrec['xfact'] = 0.0
#     satrec['xgh2'] = 0.0
#     satrec['xgh3'] = 0.0
#     satrec['xgh4'] = 0.0
#     satrec['xh2'] = 0.0
#     satrec['xh3'] = 0.0
#     satrec['xi2'] = 0.0
#     satrec['xi3'] = 0.0
#     satrec['xl2'] = 0.0
#     satrec['xl3'] = 0.0
#     satrec['xl4'] = 0.0
#     satrec['xlamo'] = 0.0
#     satrec['zmol'] = 0.0
#     satrec['zmos'] = 0.0
#     satrec['atime'] = 0.0
#     satrec['xli'] = 0.0
#     satrec['xni'] = 0.0
#     # sgp4fix add opsmode
#     satrec['operationmode'] = opsmode
#     satrec['error'] = 0
#     # sgp4fix - note the following variables are also passed directly via
#     # satrec.
#     # it is possible to streamline the sgp4init call by deleting the "x"
#     # variables, but the user would need to set the satrec.* values first. we
#     # include the additional assignment in case tle2satrec is not used.
#     satrec['bstar'] = xbstar
#     # sgp4fix allow additional parameters in the struct
#     satrec['ndot'] = xndot
#     satrec['nddot'] = xnddot
#     satrec['ecco'] = xecco
#     satrec['argpo'] = xargpo
#     satrec['inclo'] = xinclo
#     satrec['mo'] = xmo
#     # sgp4fix rename variables to clarify which mean motion is intended
#     satrec['no_kozai'] = xno_kozai
#     satrec['nodeo'] = xnodeo
#     # single averaged mean elements
#     satrec['am'] = 0.0
#     satrec['em'] = 0.0
#     satrec['im'] = 0.0
#     satrec['Om'] = 0.0
#     satrec['mm'] = 0.0
#     satrec['nm'] = 0.0
#     #     -------------------- wgs-72 earth constants -----------------
#     #     sgp4fix identify constants and allow alternate values
#     # sgp4fix switch to satrec['so'] only one call is needed to initialize
#     # constants
#     #global tumin mu re xke j2 j3 j4 j3oj2
#     gravc = getgravc(whichconst)
#     satrec = satrec | gravc #adds gravitional constants to satrec dictionary

#     ss = 78.0 / satrec['re'] + 1.0
#     qzms2t = ((120.0 - 78.0) / satrec['re']) ** 4
#     x2o3 = 2.0 / 3.0
#     # sgp4fix divisor for divide by zero check on inclination
#     # the old check used 1.0 + cos(pi-1.0e-9), but then compared it to
#     # 1.5 e-12, so the threshold was changed to 1.5e-12 for consistancy
#     temp4 = 1.5e-12
#     satrec['init'] = 'y'
#     satrec['t'] = 0.0
#     satrec['method'], ainv, ao, satrec['con41'], con42, cosio, cosio2, eccsq, \
#         omeosq, posq, rp, rteosq, sinio, satrec['gsto'], satrec['no'] \
#             = initl(satrec['xke'], satrec['j2'], satrec['ecco'], epoch,
#                     satrec['inclo'], satrec['no_kozai'],
#                     satrec['operationmode'])
#     satrec['a'] = (satrec['no'] * satrec['tumin']) ** (- 2.0 / 3.0)
#     satrec['alta'] = satrec['a'] * (1.0 + satrec['ecco']) - 1.0
#     satrec['altp'] = satrec['a'] * (1.0 - satrec['ecco']) - 1.0
#     # sgp4fix remove this check as it is unnecessary
#     # the mrt check in sgp4 handles decaying satellite cases even if the starting
#     #if (rp < 1.0)
#     #   printf("# *** satn#d epoch elts sub-orbital ***\n", satn);
#     #    satrec['error'] = 5;

#     if ((omeosq >= 0.0) or (satrec['no'] >= 0.0)):
#         satrec['isimp'] = 0
#         if (rp < (220.0 / satrec['re'] + 1.0)):
#             satrec['isimp'] = 1
#         sfour = ss
#         qzms24 = qzms2t
#         perige = (rp - 1.0) * satrec['re']
#         # - for perigees below 156 km, s and qoms2t are altered -
#         if (perige < 156.0):
#             sfour = perige - 78.0
#             if (perige < 98.0):
#                 sfour = 20.0
#             qzms24 = ((120.0 - sfour) / satrec['re']) ** 4.0
#             sfour = sfour / satrec['re'] + 1.0
#         pinvsq = 1.0 / posq
#         tsi = 1.0 / (ao - sfour)
#         satrec['eta'] = ao * satrec['ecco'] * tsi
#         etasq = satrec['eta'] * satrec['eta']
#         eeta = satrec['ecco'] * satrec['eta']
#         psisq = abs(1.0 - etasq)
#         coef = qzms24 * tsi ** 4.0
#         coef1 = coef / psisq ** 3.5
#         cc2 = (coef1 * satrec['no']
#                * (ao * (1.0 + 1.5 * etasq + eeta * (4.0 + etasq))
#                   + 0.375 * satrec['j2'] * tsi / psisq * satrec['con41']
#                   * (8.0 + 3.0 * etasq * (8.0 + etasq))))
#         satrec['cc1'] = satrec['bstar'] * cc2
#         cc3 = 0.0
#         if (satrec['ecco'] > 0.0001):
#             cc3 = (-2.0 * coef * tsi * satrec['j3oj2'] * satrec['no'] * sinio
#                    / satrec['ecco'])
#         satrec['x1mth2'] = 1.0 - cosio2
#         satrec['cc4'] = (2.0 * satrec['no'] * coef1 * ao * omeosq
#                          * (satrec['eta'] * (2.0 + 0.5 * etasq)
#                             + satrec['ecco'] * (0.5 + 2.0 * etasq)
#                             - satrec['j2'] * tsi / (ao * psisq)
#                             * (- 3.0 * satrec['con41']
#                                * (1.0 - 2.0 * eeta + etasq * (1.5 - 0.5 * eeta))
#                                + 0.75 * satrec['x1mth2']
#                                * (2.0 * etasq - eeta * (1.0 + etasq))
#                                * math.cos(2.0 * satrec['argpo']))))
#         satrec['cc5'] = (2.0 * coef1 * ao * omeosq *
#                          (1.0 + 2.75 * (etasq + eeta) + eeta * etasq))
#         cosio4 = cosio2 * cosio2
#         temp1 = 1.5 * satrec['j2'] * pinvsq * satrec['no']
#         temp2 = 0.5 * temp1 * satrec['j2'] * pinvsq
#         temp3 = - 0.46875 * satrec['j4'] * pinvsq * pinvsq * satrec['no']
#         satrec['mdot'] = (satrec['no'] + 0.5 * temp1 * rteosq * satrec['con41']
#                           + 0.0625 * temp2 * rteosq
#                           * (13.0 - 78.0 * cosio2 + 137.0 * cosio4))
#         satrec['argpdot'] = (-0.5 * temp1 * con42 + 0.0625 * temp2
#                              * (7.0 - 114.0 * cosio2 + 395.0 * cosio4)
#                              + temp3 * (3.0 - 36.0 * cosio2 + 49.0 * cosio4))
#         xhdot1 = - temp1 * cosio
#         satrec['nodedot'] = (xhdot1 + (0.5 * temp2 * (4.0 - 19.0 * cosio2)
#                                        + 2.0 * temp3 * (3.0 - 7.0 * cosio2))
#                              * cosio)
#         xpidot = satrec['argpdot'] + satrec['nodedot']
#         satrec['omgcof'] = satrec['bstar'] * cc3 * math.cos(satrec['argpo'])
#         satrec['xmcof'] = 0.0
#         if (satrec['ecco'] > 0.0001):
#             satrec['xmcof'] = - x2o3 * coef * satrec['bstar'] / eeta
#         satrec['nodecf'] = 3.5 * omeosq * xhdot1 * satrec['cc1']
#         satrec['t2cof'] = 1.5 * satrec['cc1']
#         # sgp4fix for divide by zero with xinco = 180 deg
#         if (abs(cosio + 1.0) > 1.5e-12):
#             satrec['xlcof'] = (-0.25 * satrec['j3oj2'] * sinio
#                                * (3.0 + 5.0 * cosio) / (1.0 + cosio))
#         else:
#             satrec['xlcof'] = (-0.25 * satrec['j3oj2'] * sinio
#                                * (3.0 + 5.0 * cosio) / temp4)
#         satrec['aycof'] = - 0.5 * satrec['j3oj2'] * sinio
#         satrec['delmo'] = (1.0 + satrec['eta'] * math.cos(satrec['mo'])) ** 3
#         satrec['sinmao'] = math.sin(satrec['mo'])
#         satrec['x7thm1'] = 7.0 * cosio2 - 1.0
#         # --------------- deep space initialization -------------
#         if ((2 * math.pi / satrec['no']) >= 225.0):
#             satrec['method'] = 'd'
#             satrec['isimp'] = 1
#             tc = 0.0
#             inclm = satrec['inclo']
#             (sinim, cosim, sinomm, cosomm, snodm, cnodm, day, satrec['e3'],
#              satrec['ee2'], em, emsq, gam, satrec['peo'], satrec['pgho'],
#              satrec['pho'], satrec['pinco'], satrec['plo'], rtemsq,
#              satrec['se2'], satrec['se3'], satrec['sgh2'], satrec['sgh3'],
#              satrec['sgh4'], satrec['sh2'], satrec['sh3'], satrec['si2'],
#              satrec['si3'], satrec['sl2'], satrec['sl3'], satrec['sl4'],
#              s1, s2, s3, s4, s5, s6, s7, ss1, ss2, ss3, ss4, ss5, ss6, ss7,
#              sz1, sz2, sz3, sz11, sz12, sz13, sz21, sz22, sz23,
#              sz31, sz32, sz33, satrec['xgh2'], satrec['xgh3'], satrec['xgh4'],
#              satrec['xh2'], satrec['xh3'], satrec['xi2'], satrec['xi3'],
#              satrec['xl2'], satrec['xl3'], satrec['xl4'], nm, z1, z2, z3, z11,
#              z12, z13, z21, z22, z23, z31, z32, z33, satrec['zmol'],
#              satrec['zmos']) = dscom(epoch, satrec['ecco'], satrec['argpo'],
#                                      tc, satrec['inclo'], satrec['nodeo'],
#                                      satrec['no'])
#             (satrec['ecco'], satrec['inclo'], satrec['nodeo'], satrec['argpo'],
#              satrec['mo']) = dpper(satrec['e3'], satrec['ee2'],
#                                    satrec['peo'], satrec['pgho'],
#                                    satrec['pho'], satrec['pinco'],
#                                    satrec['plo'], satrec['se2'],
#                                    satrec['se3'], satrec['sgh2'],
#                                    satrec['sgh3'], satrec['sgh4'],
#                                    satrec['sh2'], satrec['sh3'],
#                                    satrec['si2'], satrec['si3'],
#                                    satrec['sl2'], satrec['sl3'],
#                                    satrec['sl4'], satrec['t'],
#                                    satrec['xgh2'], satrec['xgh3'],
#                                    satrec['xgh4'], satrec['xh2'],
#                                    satrec['xh3'], satrec['xi2'],
#                                    satrec['xi3'], satrec['xl2'],
#                                    satrec['xl3'], satrec['xl4'],
#                                    satrec['zmol'], satrec['zmos'], inclm,
#                                    satrec['init'], satrec['ecco'],
#                                    satrec['inclo'], satrec['nodeo'],
#                                    satrec['argpo'], satrec['mo'],
#                                    satrec['operationmode'])
#             argpm = 0.0
#             nodem = 0.0
#             mm = 0.0
#             (em, argpm, inclm, mm, nm, nodem, satrec['irez'], satrec['atime'],
#              satrec['d2201'], satrec['d2211'], satrec['d3210'],
#              satrec['d3222'], satrec['d4410'], satrec['d4422'],
#              satrec['d5220'], satrec['d5232'], satrec['d5421'],
#              satrec['d5433'], satrec['dedt'], satrec['didt'], satrec['dmdt'],
#              dndt, satrec['dnodt'], satrec['domdt'], satrec['del1'],
#              satrec['del2'], satrec['del3'], satrec['xfact'], satrec['xlamo'],
#              satrec['xli'], satrec['xni']) = \
#                 dsinit(satrec['xke'], cosim, emsq, satrec['argpo'], s1, s2, s3,
#                        s4, s5, sinim, ss1, ss2, ss3, ss4, ss5, sz1, sz3, sz11,
#                        sz13, sz21, sz23, sz31, sz33, satrec['t'], tc,
#                        satrec['gsto'], satrec['mo'], satrec['mdot'],
#                        satrec['no'], satrec['nodeo'], satrec['nodedot'],
#                        xpidot, z1, z3, z11, z13, z21, z23, z31, z33, em,
#                        argpm, inclm, mm, nm, nodem, satrec['ecco'], eccsq)
#         # ----------- set variables if not deep space -----------
#         if (satrec['isimp'] != 1):
#             cc1sq = satrec['cc1'] * satrec['cc1']
#             satrec['d2'] = 4.0 * ao * tsi * cc1sq
#             temp = satrec['d2'] * tsi * satrec['cc1'] / 3.0
#             satrec['d3'] = (17.0 * ao + sfour) * temp
#             satrec['d4'] = 0.5 * temp * ao * tsi * (221.0 * ao + 31.0 * sfour) * satrec['cc1']
#             satrec['t3cof'] = satrec['d2'] + 2.0 * cc1sq
#             satrec['t4cof'] = (0.25 * (3.0 * satrec['d3'] + satrec['cc1'] *
#                                        (12.0 * satrec['d2'] + 10.0 * cc1sq)))
#             satrec['t5cof'] = (0.2 * (3.0 * satrec['d4']
#                                       + 12.0 * satrec['cc1'] * satrec['d3']
#                                       + 6.0 * satrec['d2'] * satrec['d2']
#                                       + 15.0 * cc1sq * (2.0 * satrec['d2']
#                                                         + cc1sq)))

#     # finally propogate to zero epoch to initialise all others.
#     # sgp4fix take out check to let satellites process until they are actually below earth surface
#     #if(satrec['error'] == 0)
#     satrec, satrec['r'], satrec['v'] = sgp4(satrec, 0.0)

#     satrec['init'] = 'n'

#     return satrec

# def jday(yr: int, mon: int, day: int, hr: int, min: int, sec: float):
#     """this function finds the julian date given the year, month, day, and
#     time.

#     Parameters
#     ----------
#     yr : int
#         years: 1900 to 2100
#     mon : int
#         months: 1 to 12
#     day : int
#         days: 1 to 31
#     hr : int
#         hours: 0 to 23
#     min : int
#         minutes: 0 to 59
#     sec : float
#         seconds: 0 to 59.99

#     Returns
#     -------
#     jd : float
#         julian date: days from 4713 bc
#     jdfrac: float
#         julian date fraction of a day: 0.0 to 1.0
#     """

#     jd = 367.0 * yr  \
#             - math.floor((7 * (yr + math.floor((mon + 9) / 12.0))) * 0.25)   \
#             + math.floor(275 * mon / 9.0) \
#             + day + 1721013.5   # use - 678987.0 to go to mjd directly
#     jdfrac = (sec + min * 60.0 + hr *3600.0) / 86400.0

#     # check jdfrac
#     if jdfrac > 1.0:
#         jd = jd + math.floor(jdfrac)
#         jdfrac = jdfrac - math.floor(jdfrac)

#     #  - 0.5 * sign(100.0 * yr + mon - 190002.5) + 0.5
#     return jd, jdfrac

# def days2mdh (year: int, days: float):
#     """this function converts the day of the year, days, to the equivalent month
#     day, hour, minute and second.

#     Parameters
#     ----------
#     year : int
#         year: 1900 to 2100
#     days : float
#         julian day of the year: 0 to 366.0

#     Returns
#     -------
#     mon : int
#         month: 1 to 12
#     day : int
#         day: 1 to 31
#     hr : int
#         hour: 0 to 23
#     min : int
#         minutes: 0 to 59
#     sec: float
#         seconds: 0 to 59.99
#     """

#     # --------------- set up array of days in month  --------------
#     lmonth = np.zeros(12)
#     for i in range(12):
#         lmonth[i] = 31
#         if i == 1:
#             lmonth[i] = 28
#         if (i == 3 or i == 5 or i == 8 or i == 10):
#             lmonth[i] = 30

#     dayofyr = math.floor(days)

#     # ----------------- find month and day of month ---------------
#     if (np.fmod(year-1900, 4) == 0):
#         lmonth[1] = 29

#     i = 0
#     inttemp = 0
#     while (dayofyr > inttemp + lmonth[i]) and (i < 11):
#         inttemp = inttemp + lmonth[i]
#         i = i+1

#     mon = i+1
#     day = dayofyr - inttemp

#     # ----------------- find hours minutes and seconds ------------
#     temp = (days - dayofyr)*24.0
#     hr = np.fix(temp)
#     temp = (temp-hr) * 60.0
#     min = np.fix(temp)
#     sec = (temp-min) * 60.0
#     sec = round(sec, 3)
#     if (sec == 60.0):
#         sec = 0.0
#         min = min + 1


#     return mon, day, hr, min, sec

# def tle2satrec(longstr1: str, longstr2: str, typerun: str,
#                typeinput, opsmode: str, whichconst: str):
#     """this function converts the two line element set character string data to
#     variables and initializes the sgp4 variables. several intermediate varaibles
#     and quantities are determined. note that the result is a structure so multiple
#     satellites can be processed simultaneously without having to reinitialize. the
#     verification mode is an important option that permits quick checks of any
#     changes to the underlying technical theory. this option works using a
#     modified tle file in which the start, stop, and delta time values are
#     included at the end of the second line of data. this only works with the
#     verification mode. the catalog mode simply propagates from -1440 to 1440 min
#     from epoch and is useful when performing entire catalog runs.

#     Parameters
#     ----------
#     longstr1 : str
#         TLE character string
#     longstr2 : str
#         TLE character string
#     typerun : character for mode of SGP4 execution
#         'c' = catalog mode (propagates at 20 min timesteps from
#             one day before epoch to one day after)
#         'v' = verification mode (propagates according to start,
#             stop, and timestep specified in longstr2)
#         'u' = user input, whatever
#     typeinput : type of manual input
#         used for commented out 'm' typerun - currently unused
#     opsmode : str
#         satrec opsmode
#     whichconst : str
#         which set of constants to use: wgs721, wgs72, wgs84, egm08
#     """

#     # sgp4fix no longer needed, put in satrec
#     # global tumin re xke j2 j3 j4 j3oj2

#     # Needs a constant in space_constants?
#     xpdotp   =  1440.0 / (2.0*math.pi)   # 229.1831180523293  # [rev/day]/[rad/min]

#     year   = 0
#     satrec = {}
#     satrec['error'] = 0


#     longstr1 = list(longstr1)
#     longstr2 = list(longstr2)

#     # set the implied decimal points since doing a formated read
#     # fixes for bad input data values (missing, ...)
#     for j in range(10, 16):
#         if (longstr1[j] == ' '):
#             longstr1[j] = '_'



#     if (longstr1[44] != ' '):
#         longstr1[43] = longstr1[44]

#     longstr1[44] = '.'

#     if (longstr1[7] == ' '):
#         longstr1[7] = 'U'


#     if (longstr1[9] == ' '):
#         longstr1[9] = '.'


#     for j in range(45, 50):
#         if (longstr1[j] == ' '):
#             longstr1[j] = '0'


#     if (longstr1[51] == ' '):
#         longstr1[51] = '0'

#     if (longstr1[53] != ' '):
#         longstr1[52] = longstr1[53]

#     longstr1[53] = '.'

#     longstr2[25] = '.'

#     for j in range(26, 33):
#         if (longstr2[j] == ' '):
#             longstr2[j] = '0'



#     if (longstr1[62] == ' '):
#         longstr1[62] = '0'


#     if ((len(longstr1) < 68) or (longstr1[67] == ' ')):
#         longstr1[67] = '0'

#     longstr1 = "".join(longstr1)
#     longstr2 = "".join(longstr2)

#     # parse first line
#     carnumb = float(longstr1[0])
#     satrec['satnum'] = float(longstr1[2:7])
#     satrec['classification'] = longstr1[7]
#     satrec['intldesg'] = longstr1[9:17]
#     satrec['epochyr'] = float(longstr1[18:20])
#     satrec['epochdays'] = float(longstr1[20:32])
#     satrec['ndot'] = float(longstr1[33:43])
#     satrec['nddot'] = float(longstr1[43:50])
#     nexp = float(longstr1[50:52])
#     satrec['bstar'] = float(longstr1[52:59])
#     ibexp = float(longstr1[59:61])
#     numb = float(longstr1[62])
#     satrec['elnum'] = float(longstr1[64:68])

#     # parse second line
#     cardnumb = float(longstr2[0])
#     satrec['satnum'] = float(longstr2[2:7])
#     satrec['inclo'] = float(longstr2[7:16])
#     satrec['nodeo'] = float(longstr2[16:25])
#     satrec['ecco'] = float(longstr2[25:33])
#     satrec['argpo'] = float(longstr2[33:42])
#     satrec['mo'] = float(longstr2[42:51])
#     satrec['no_kozai'] = float(longstr2[51:63])
#     satrec['revnum'] = float(longstr2[63:68])

#     # if (typerun == 'v'):
#     #     startmfe = float(longstr2[69:81])
#     #     stopmfe  = float(longstr2[82:96])
#     #     deltamin = float(longstr2[96:105])
#     # perform complete catalog evaluation
#     if (typerun == 'c'):
#         startmfe =  -1440.0
#         stopmfe  =  1440.0
#         deltamin = 20.0
#     # user input
#     if (typerun == 'u'):
#         startmfe =  0.0
#         stopmfe  =  14400.0
#         deltamin = 1440.0

#     # ---- find no, ndot, nddot ----
#     satrec['no_kozai'] = satrec['no_kozai'] / xpdotp #//* rad/min
#     satrec['nddot'] = satrec['nddot'] * 10.0**nexp
#     # note the implied decimal is set when adjusting longstr1 above
#     satrec['bstar'] = satrec['bstar'] * 10.0**ibexp

#     # ---- convert to sgp4 units ----
#     #    satrec['a']    = (satrec['no']*tumin)^(-2/3)                # [er]
#     satrec['ndot'] = satrec['ndot'] / (xpdotp * 1440.0)          # [rad/min^2]
#     satrec['nddot'] = satrec['nddot'] / (xpdotp * 1440.0 * 1440)     # [rad/min^3]

#     # ---- find standard orbital elements ----
#     satrec['inclo'] = satrec['inclo'] * deg2rad
#     satrec['nodeo'] = satrec['nodeo'] * deg2rad
#     satrec['argpo'] = satrec['argpo'] * deg2rad
#     satrec['mo'] = satrec['mo'] * deg2rad

#     # sgp4fix not needed here
#     #    satrec['alta'] = satrec['a']*(1.0 + satrec['ecco']) - 1.0
#     #    satrec['altp'] = satrec['a']*(1.0 - satrec['ecco']) - 1.0

#     # ----------------------------------------------------------------
#     # find sgp4epoch time of element set
#     # remember that sgp4 uses units of days from 0 jan 1950 (sgp4epoch)
#     # and minutes from the epoch (time)
#     # --------------------------------------------------------------

#     # ------------- temp fix for years from 1957-2056 ----------------
#     # ------ correct fix will occur when year is 4-digit in 2le ------
#     if (satrec['epochyr'] < 57):
#         year = satrec['epochyr'] + 2000
#     else:
#         year = satrec['epochyr'] + 1900


#     mon, day, hr, minute, sec = days2mdh(year, satrec['epochdays'])
#     satrec['jdsatepoch'], satrec['jdsatepochf'] = jday(year, mon, day,
#                                                            hr, minute, sec)

#     # default values
#     startmfe = 0.0
#     stopmfe  = 1440.0
#     deltamin = 1.0

#     # input start stop times manually
#     if ((typerun != 'v') and (typerun != 'c')  and (typerun != 'u')):
#         # ------------- enter start/stop ymd hms values --------------------
#         if (typeinput == 'e'):
#             startyear = int(input('input start year: '))
#             startmon  = int(input('input start mon: '))
#             startday  = int(input('input start day: '))
#             starthr   = int(input('input start hr: '))
#             startmin  = int(input('input start min: '))
#             startsec  = float(input('input start sec: '))
#             jdstart, jdstartf = jday(startyear, startmon, startday,
#                                          starthr, startmin, startsec)

#             stopyear = int(input('input stop year: '))
#             stopmon  = int(input('input stop mon: '))
#             stopday  = int(input('input stop day: '))
#             stophr   = int(input('input stop hr: '))
#             stopmin  = int(input('input stop min: '))
#             stopsec  = float(input('input stop sec: '))
#             jdstop, jdstopf = jday(stopyear, stopmon, stopday, stophr,
#                                        stopmin, stopsec)

#             startmfe = (jdstart + jdstartf - satrec['jdsatepoch']
#                         - satrec['jdsatepochf']) * 1440.0
#             stopmfe  = (jdstop + jdstopf - satrec['jdsatepoch']
#                         - satrec['jdsatepochf']) * 1440.0
#             deltamin = float(input('input time step in minutes: '))

#         # -------- enter start/stop year and days of year values -----------
#         if (typeinput == 'd'):
#             startyear    = int(input('input start year: '))
#             startdayofyr = float(input('input start dayofyr: '))
#             stopyear     = int(input('input stop year: '))
#             stopdayofyr  = float(input('input stop dayofyr: '))

#             mon, day, hr, minute, sec = days2mdh(startyear, startdayofyr)
#             jdstart, jdstartf = jday(startyear, mon, day, hr, minute, sec)
#             mon, day, hr, minute, sec = days2mdh(stopyear, stopdayofyr)
#             jdstop, jdstopf = jday(stopyear, mon, day, hr, minute, sec)

#             startmfe = (jdstart + jdstartf - satrec['jdsatepoch']
#                         - satrec['jdsatepochf']) * 1440.0
#             stopmfe  = (jdstop + jdstopf - satrec['jdsatepoch']
#                         - satrec['jdsatepochf']) * 1440.0
#             deltamin = float(input('input time step in minutes: '))

#         # ------------------ enter start/stop mfe values -------------------
#         if (typeinput == 'm'):
#             startmfe = float(input('input start mfe: '))
#             stopmfe  = float(input('input stop mfe: '))
#             deltamin = float(input('input time step in minutes: '))




#     # ------------- initialize the orbit at sgp4epoch --------------
#     sgp4epoch = satrec['jdsatepoch'] + satrec['jdsatepochf'] - 2433281.5 # days since 0 Jan 1950
#     satrec = sgp4init(whichconst, opsmode, satrec,
#                         satrec['jdsatepoch'] + satrec['jdsatepochf'] - 2433281.5,
#                         satrec['bstar'], satrec['ndot'], satrec['nddot'],
#                         satrec['ecco'], satrec['argpo'], satrec['inclo'],
#                         satrec['mo'], satrec['no_kozai'],satrec['nodeo'])
#     return startmfe, stopmfe, deltamin, satrec



# def TLE_to_ECI():
#     # myfile = open("iss.txt", "r")
#     # myfile = open("gmv_NYC.txt")
#     # myfile = open("gmv_Chicago.txt")
#     # myfile = open("Starship_launch_4.txt")
#     # myfile = open("gmv_tle.txt")
#     # myfile = open("gmv_San_francisco.txt")
#     # myfile = open("gmv_SF_1.txt")
#     # myfile = open("gmv_San_francisco_full_orbit.txt")
#     myfile = open("gmv_London.txt")
#     # myfile = open("gmv_Paris.txt")
#     # myfile = open("gmv_Tokyo.txt")
    
#     # myfile = open("GOES.txt")
#     # myfile = open("GOES_payload.txt")
#     myline = myfile.readlines()
#     lines = len(myline)
#     line_no = 0
    
#     # num_lines = sum([1 for i in open("iss.txt","r").readlines() if i.strip()])
#     # print('num_lines: ', num_lines)
#     opsmode = 'a'
#     arcsec2rad = math.pi / (3600.0 * 180)
#     rad2arcsec = 1 / arcsec2rad 
#     rad2deg = 180.0 / math.pi
# ###added
#     deg2rad = math.pi / 180.0   
#     twopi = 2.0 * math.pi    
#     whichconst = 'wgs72'
#     eqeterms = 2
#     undefined = float('nan')
#     smalle6 = 1.0e-6
#     smalle8 = 1.0e-8
#     small = 1.0e-10
#     smalle12 = 1.0e-12
#     smalle18 = 1.0e-18
#     earthrot = 7.292115e-5     # rad /s  old 7.29211514670698e-05
#     mu = 398600.4415    
#     infinite = math.inf
#     halfpi = math.pi * 0.5
#     for line in myline:
#         # if not line.strip():
#         #     continue
#         if (line_no == lines-2):
#             line1 = line
#         if (line_no == lines-1):
#             line2 = line
#         line_no = line_no + 1
        
#     myfile.close() 
#     typerun = 'v'
#     startmfe, stopmfe, deltamin, satrec = tle2satrec(line1, line2,
#                                                     typerun,'e', opsmode,
#                                                     whichconst)
#     satrec, ro, vo = sgp4(satrec, 0.0)

#     rteme = np.array([[ro[0]], [ro[1]], [ro[2]]])
#     vteme = np.array([[vo[0]], [vo[1]], [vo[2]]])
#     ateme = np.array([0,0,0])


#     jdutco = 2460468.0500463    
#     jdut1 = jdutco;
            
#     ttt = (jdut1-2451545.0)/36525.0;
#     conv = np.pi / (180.0*3600.0);
#     ddpsi = -0.052195 * conv; #" to rad
#     ddeps = -0.003875 * conv;

#     print('rteme: ', rteme)

#     r_ECI, v_ECI, aeci = teme2eci(rteme, vteme, ateme, ttt, ddpsi, ddeps)
#     print('reci: ', r_ECI)
#     print('veci: ', v_ECI)
# # reci = np.array(reci[0]])

#     r_ECI = r_ECI.reshape(1,-1).flatten().tolist()
#     v_ECI = v_ECI.reshape(1,-1).flatten().tolist()
#     #---------------------------------Datetime-------------------------------------
#     s_y = line1[18:20]
#     year = '20' + s_y
#     print('year ', year)
    
#     # initializing day number
#     day_num = line1[20:23]
     
#     # print day number
#     print("The day number : " + str(day_num))
     
#     # adjusting day num
#     day_num.rjust(3 + len(day_num), '0')
      
#     # converting to date
#     res = datetime.strptime(year + "-" + day_num, "%Y-%j").strftime("%m-%d-%Y")
     
#     # printing result
#     print("Resolved date : " + str(res))
#     print("Resolved date : " + res[3:5])
    
#     mon = res[0:2]
#     daY = res[3:5]
    
#     daY = daY.replace("0", "")
#     print("mon : ", mon)


#     #-------------------------------Ballistic Co-efficient-------------------------
#     BC = line1[34:43]
#     BC = '0' + BC
#     print("BC : " , BC)
#     #-------------------------------Time_calculation-------------------------------
    
#     time_decimal = line1[23:32]
#     time_decimal = '0' + time_decimal
#     print("time_decimal : ", time_decimal)
    
#     time_decimal = float(time_decimal)
    
#     sec = (time_decimal*8.64e+7)/1000
#     print('-------sec-------', sec)
    
#     hrs = np.linspace(0, 24, 24)
#     minu = np.linspace(0, 60, 60)
#     for i in range(0,len(hrs)):
#         calc_hr = sec - 3600*hrs[i]
#         if (calc_hr < 3600):
#             break
      
#     for j in range(0,len(minu)):
#         calc_min = calc_hr - 60*minu[j]
#         if (calc_min < 60):
#             break
        
#     print('Hours: ', hrs[i])  
#     print('Minutes: ', minu[j])
#     print('Seconds: ', calc_min)
    
#     #----------------------------Conversion_to_float-------------------------------
    
#     year = float(year)
#     month = float(mon)
#     day = float(daY)
#     hours = float(hrs[i])
#     minutes = float(minu[j])
#     seconds = float(calc_min)
    
#     # #----------------------------------------------------------------
#     # satellites = EarthSatellite(line1, line2, 'ISS (ZARYA)')
#     # ts = api.load.timescale()
#     # # print('ts: ', ts)
#     # # t = ts.utc(2024, 5, 30, 1, 18, 30.999)
#     # t = ts.utc(year, month, day, hours, minutes, seconds)
#     # p = satellites.at(t)
#     # r_ECI = p.position.km
#     # print('r_ECI: ', r_ECI)      #------------eci------------
    
#     # v_ECI = p.velocity.km_per_s  
#     # # print('v_ECI: ', v_ECI )
    
#     return r_ECI, v_ECI, year, month, day, hours, minutes, seconds, BC


















