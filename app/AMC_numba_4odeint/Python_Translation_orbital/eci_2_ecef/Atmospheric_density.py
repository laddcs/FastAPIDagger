# -*- coding: utf-8 -*-
"""
Created on Sat Jul 20 23:15:07 2024

@author: abhij
"""
import numpy as np
import warnings
from pkg_resources import resource_filename
from numba import njit

# Some physical constants at sea level
R0_ = 6371.0008 # volumetric radius of the Earth, [km] 
g0_ = 9.80665 # standard gravity acceleration, [m/s^2]
M0_ = 28.9644 # mean molecular weight, [kg/kmol]
R_air_ = 8314.32/M0_ # gas constant for dry air, [J/kg/K]
gamma_ = 1.4 # specific heat ratio, namely the ratio of constant-pressure to constant-volume specific heat
T0_ = 288.15 # temperature, [K]
p0_ = 101325 # pressure, [Pa]
h0_ = 0 # height, [km] 

pi = np.pi
twopi = 2*np.pi  
fourpi = 4*np.pi
degrad = pi / 180
al10 = np.log(10)

avogad = 6.02257e26 # The Avogadro's number in mks units (molecules/kmol)
pivo2 = 1.5707963
pivo4 = 1.5707963  

rstar = 8314.32 # The universal gas-constant in mks units (joules/K/kmol)

x = np.arange(0.5,48)/24

@njit
def lapse_tp(t_lower, p_lower, lr, h_lower, h_upper):
    '''
    Calculate the temperature and pressure at a given geopotential altitude above base of a specific layer.
    The temperature is computed by the linear interpolation with the slope defined by lapse rates. 
    The pressure is computed from the hydrostatic equations and the perfect gas law. 
    See the detailed documentation in http://www.pdas.com/hydro.pdf

    Usage:
    [t_upper, p_upper] = lapse_tp(t_lower, p_lower, lr, h_lower, h_upper)

    Inputs:
    t_lower -> [float] temperature[K] at the lower boundary of the subset in the specific layer
    p_lower -> [float] pressure[Pa] at the lower boundary of the subset in the specific layer
    lr -> [float] lapse rate[K/m] for the specific layer
    h_lower -> [float] geopotential altitude[m] at the lower boundary of the subset in the specific layer
    h_upper -> [float] geopotential altitude[m] at the upper boundary of the subset in the specific layer
    
    Outputs:
    t1 -> [float] temperature[K] at the upper boundary of the subset in the specific layer
    p1 -> [float] pressure[Pa] at the upper boundary of the subset in the specific layer
    
    Reference: Public Domain Aeronautical Software(http://www.pdas.com/atmos.html) 
               https://gist.github.com/buzzerrookie/5b6438c603eabf13d07e
    '''
    R_air,g0 = R_air_,g0_

    if lr == 0:
        t_upper = t_lower
        p_upper = p_lower * np.exp(-g0 / R_air / t_lower * (h_upper - h_lower)*1e3)
    else:
        t_upper = t_lower + lr * (h_upper - h_lower)
        p_upper = p_lower * (t_upper / t_lower) ** (-g0 / (lr/1e3) / R_air)

    return t_upper,p_upper

@njit
def ussa76(h):
    '''
    Implements the U.S. Standard Atmosphere 1976(USSA76) up to 86km. 
    The standard atmosphere is defined as a set of layers by specified geopotential altitudes and lapse rates.
    The temperature is computed by linear interpolation with the slope defined by the lapse rate. 
    The pressure is computed from the hydrostatic equations and the perfect gas law; the density follows from the perfect gas law. 

    Usage:
    [rho, T, P, C, eta, Kc] = ussa76(h)

    Inputs:
    h -> [float] geopotentail altitude, [km]

    Outputs:
    rho -> [float] density at a given altitude, [kg/m^3]
    T -> [float] temperature ..., [K]
    P -> [float] pressure ..., [Pa]
    C -> [float] speed of sound ..., [m/s]
    eta -> [float] dynamic viscosity ..., [kg/m/s]
    Kc -> [float] thermal conductivity ..., [J/(m*s*K)]
    
    Note: the geometric altitude should be in [-0.611,86] km, otherwise the output will be extrapolated for those input altitudes.

    Reference: 
        U.S. Standard Atmosphere, 1976, U.S. Government Printing Office, Washington, D.C. 
        Public Domain Aeronautical Software(http://www.pdas.com/atmos.html) 
        https://gist.github.com/buzzerrookie/5b6438c603eabf13d07e
        https://ww2.mathworks.cn/help/aerotbx/ug/atmosisa.
        http://www.braeunig.us/space/atmmodel.htm#USSA1976
    '''
    T0,p0,h0 = T0_,p0_,h0_
    R_air,M0,gamma = R_air_,M0_,gamma_

    # the lower atmosphere below 86km is separated into seven layers 
    geopotential_alt = [-np.inf, 11, 20, 32, 47, 51, 71, np.inf] # Geopotential altitudes above MSL, [km]

    lr = np.array([-6.5, 0, 1, 2.8, 0, -2.8, -2]) # Lapse rate, [K/km]   

    for i in range(len(lr)):
        if h <= geopotential_alt[i+1]:
            T, P = lapse_tp(T0, p0, lr[i], h0, h)
            break
        else:
            # if altitudes are greater than the first several layers, then it has to integeate these layers first.
            T0, p0 = lapse_tp(T0, p0, lr[i], h0, geopotential_alt[i+1])
            h0 = geopotential_alt[i+1]

    # density
    rho = P / (R_air * T)

    # speed of sound
    C = np.sqrt(gamma * R_air * T)

    # dynamic viscosity by Sutherland's law
    eta = 1.458e-6*T**1.5/(T+110.4) 

    # thermal conductivity
    Kc = 2.64638e-3 * T ** 1.5 / (T + 245.4 * (10 ** (-12.0 / T))) 

    return rho,T,P,C,eta,Kc

@njit
def check_altitude(zs,z_range,mode):
    '''
    Checks if altitudes are inside a valid range.

    Inputs:
    zs -> [float list/array] geometric altitude to be checked
    lower_z -> [float] lower limit of geometric altitudes
    upper_z -> [float] upper limit of geometric altitudes
    '''
    # zs = np.array([zs])

    lower_z,upper_z = z_range
    # Assert in range

    # if (zs < lower_z).any() or (zs > upper_z).any():
    #     msg_warning = "Geometric altitudes are outside the range of [{}, {}] km. Output values will be extrapolated for those heights.".format(lower_z,upper_z)
    #     msg_error = "Geometric altitudes are outside the range of [{}, {}] km.".format(lower_z,upper_z)
    #     if mode == 'warning':
    #         warnings.warn(msg_warning)      
    #     elif mode == 'error':
    #         raise Exception(msg_error)  

# @jit(nopython=True)
@njit
def vectorize(x):
    '''
    Vectorize a number(int, float) or a list to a numpy array.
    '''
    # try:
    #     # n = len(x)
    #     x = np.array([x])
    # except:
    x = np.array([x])
    return x   



@njit
def alt_conver(alts,alt_type='geometric'):
    '''
    Fulfill conversions between geometric altitudes and geopotential altitudes.  

    Usage:
    zs,hs = alt_conver(alts,'geometric') 
    or
    zs,hs = alt_conver(alts,'geopotential') 

    Inputs:
    alts -> [float list/array] geometric altitudes or geopotential altitudes, [km]
    
    Parameters:
    alt_type -> [string] 'geometric' or 'geopotential'

    Outputs:
    zs -> [float array] geometric altitudes, [km]
    hs -> [float array] geopotential altitudes, [km]
    '''

    alts = vectorize(alts)

    # R0 = R0
    R0 = R0_

    if alt_type == 'geometric': 
        zs = alts
        # from geometric altitude to geopotential altitude
        hs = zs*R0/(R0+zs)  

    elif alt_type == 'geopotential':
        hs = alts
        # from geopotential altitude to geometric altitude
        zs = hs*R0/(R0-hs)  
    return zs,hs

@njit
def coesa76(alts, alt_type='geometric'):
    '''
    Implements the U.S. Committee on Extension to the Standard Atmosphere(COESA 1976).

    Usage:
    [rhos, Ts, Ps] = coesa76(h)

    Inputs:
    alts -> [float list/array] geometric or geopotentail altitudes, [km]

    Outputs:
    rhos -> [float array] densities at a set of given altitudes, [kg/m^3]
    Ts -> [float] temperatures ..., [K]
    Ps -> [float] pressures ..., [Pa]
    
    Note: the geometric altitudes should be in [-0.611,1000] km, otherwise the output will be extrapolated for those input altitudes.

    Reference: 
        U.S. Standard Atmosphere, 1976, U.S. Government Printing Office, Washington, D.C. 
        http://www.braeunig.us/space/atmmodel.htm#USSA1976
        https://docs.poliastro.space/en/stable/index.html
    '''

    # Base altitude for the COESA 1976, [km].
    zb = np.array([86, 91, 100, 110, 120, 150, 200, 300, 500, 750, np.inf])

    # load the coefficients used to approximate density and pressure above 86km 
    # data_path = resource_filename('pyatmos', 'data/')
    # data = np.load(data_path+'coesa76_coeffs.npz')
    # rho_coeffs,p_coeffs = data['rho'],data['p']

    
    p_coeffs = np.array([[ 0.000000e+00,  2.159582e-06, -4.836957e-04, -1.425192e-01,  1.347530e+01], 
 [ 0.000000e+00,  3.304895e-05, -9.062730e-03,  6.516698e-01, -1.103037e+01], 
 [ 0.000000e+00,  6.693926e-05, -1.945388e-02,  1.719080e+00, -4.775030e+01], 
 [ 0.000000e+00, -6.539316e-05,  2.485568e-02, -3.223620e+00,  1.359355e+02], 
 [ 2.283506e-07, -1.343221e-04,  2.999016e-02, -3.055446e+00,  1.135764e+02], 
 [ 1.209434e-08, -9.692458e-06,  3.002041e-03, -4.523015e-01,  1.919151e+01], 
 [ 8.113942e-10, -9.822568e-07,  4.687616e-04, -1.231710e-01,  3.067409e+00], 
 [ 9.814674e-11, -1.654439e-07,  1.148115e-04, -5.431334e-02, -2.011365e+00], 
 [-7.835161e-11,  1.964589e-07, -1.657213e-04,  4.305869e-02, -1.477132e+01], 
 [ 2.813255e-11, -1.120689e-07,  1.695568e-04, -1.188941e-01,  1.456718e+01], 
 [ 2.813255e-11, -1.120689e-07,  1.695568e-04, -1.188941e-01,  1.456718e+01]]) 


    rho_coeffs = np.array([[ 0.000000e+00, -3.322622e-06,  9.111460e-04, -2.609971e-01,  5.944694e+00], 
 [ 0.000000e+00,  2.873405e-05, -8.492037e-03,  6.541179e-01, -2.362010e+01], 
 [-1.240774e-05,  5.162063e-03, -8.048342e-01,  5.555996e+01, -1.443338e+03], 
 [ 0.000000e+00, -8.854164e-05,  3.373254e-02, -4.390837e+00,  1.765294e+02], 
 [ 3.661771e-07, -2.154344e-04,  4.809214e-02, -4.884744e+00,  1.723597e+02], 
 [ 1.906032e-08, -1.527799e-05,  4.724294e-03, -6.992340e-01,  2.050921e+01], 
 [ 1.199282e-09, -1.451051e-06,  6.910474e-04, -1.736220e-01, -5.321644e+00], 
 [ 1.140564e-10, -2.130756e-07,  1.570762e-04, -7.029296e-02, -1.289844e+01], 
 [ 8.105631e-12, -2.358417e-09, -2.635110e-06, -1.562608e-02, -2.002246e+01], 
 [-3.701195e-12, -8.608611e-09,  5.118829e-05, -6.600998e-02, -6.137674e+00], 
 [-3.701195e-12, -8.608611e-09,  5.118829e-05, -6.600998e-02, -6.137674e+00]])

    R0 = R0_ # volumetric radius for the Earth, [km] 

    # Get geometric and geopotential altitudes
    zs,hs = alt_conver(alts, alt_type)

    # Test if altitudes are inside valid range
    check_altitude(zs,(-0.611,1e3),'warning')  

    # inds = np.zeros_like(zs,dtype=int)
    rhos,Ts,Ps = np.zeros((3,len(zs)))

    j = 0
    for z,h in zip(zs,hs):

        if z <= zb[0]: 
            rho,T,P,Cs,eta,Kc = ussa76(h)
        else:
            if z > zb[0] and z <= zb[1]:
                T = 186.8673
            elif z > zb[1] and z <= zb[3]:
                T = 263.1905 - 76.3232 * np.sqrt(1 - ((z - 91) / 19.9429) ** 2)
            elif z > zb[3] and z <= zb[4]:
                T = 240 + 12 * (z - 110)
            else:
                epsilon = (z - 120) * (R0 + 120) / (R0 + z)
                T = 1e3 - 640 * np.exp(-0.01875 * epsilon)  

            ind = np.where((z - zb) >= 0)[0][-1]

            # A 4th order polynomial is used to approximate density and pressure.  
            # This is directly taken from: http://www.braeunig.us/space/atmmodel.htm
            poly_rho = np.poly1d(rho_coeffs[ind])
            poly_p = np.poly1d(p_coeffs[ind])
            rho = np.exp(poly_rho(z))
            P = np.exp(poly_p(z))

        rhos[j],Ts[j],Ps[j] = rho,T,P
        j += 1    

        info = {'rho':rhos,'T':Ts,'P':Ps}
 
    return rho  

