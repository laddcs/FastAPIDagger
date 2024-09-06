clc
clear all

SMA = 6795.14;
a_ini = SMA*1000;
ecc_ini = 0.0004749;
incl_ini = 51.6405;
RAAN_ini = 315.0638;
argp_ini = 38.0696;
nu_ini = 0.02;


rn = h**2/(mu*(1 + e*np.cos(_nu)))

rx = rn*np.cos(nu_ini)
ry = rn*np.sin(nu_ini)
r = np.zeros(3, 6)
r[0, :] = R[0, 0, ...]*rx + R[0, 1, ...]*ry
r[1, :] = R[1, 0, ...]*rx + R[1, 1, ...]*ry
r[2, :] = R[2, 0, ...]*rx + R[2, 1, ...]*ry