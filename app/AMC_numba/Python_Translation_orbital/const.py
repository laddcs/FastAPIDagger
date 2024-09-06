# -*- coding: utf-8 -*-
"""
Created on Tue Jun  4 10:38:30 2024

@author: abhij
"""
import numpy as np

pi = 3.141592653589793

small = 1.0e-10;

infinite  = 999999.9;
undefined = 999999.1;

# -------------------------  mathematical  --------------------
rad    = 180.0 / pi;
twopi  = 2.0 * pi;
halfpi = pi * 0.5;

# -------------------------  conversions  ---------------------
ft2m    =    0.3048;
mile2m  = 1609.344;
nm2m    = 1852;
mile2ft = 5280;
mileph2kmph = 0.44704;
nmph2kmph   = 0.5144444;

# -----------------------  physical constants  ----------------
# EGM-08 constants used here
re         = 6378.1363;         # km
flat       = 1.0/298.257223563;
earthrot   = 7.292115e-5;       # rad/s  old 7.29211514670698e-05
mu         = 398600.4415;       # km3/s2
mum        = 3.986004415e14;    # m3/s2

# derived constants from the base values
eccearth = np.sqrt(2.0*flat - flat**2);
eccearthsqrd = eccearth**2;

renm = re / nm2m;
reft = re * 1000.0 / ft2m;

tusec = np.sqrt(pow(re,3)/mu);
tumin = tusec / 60.0;
tuday = tusec / 86400.0;
tudaysid = tusec / 86164.090524;

omegaearthradptu  = earthrot * tusec;
omegaearthradpmin = earthrot * 60.0;

velkmps = np.sqrt(mu / re);
velftps = velkmps * 1000.0/ft2m;
velradpmin = velkmps * 60.0/re;
 

degpsec = (180.0 / pi) / tusec;
radpday = 2.0 * pi * 1.002737909350795;

speedoflight = 299792.458; #% km/s
au = 149597870.7;          #% km
earth2moon = 384400.0;     #% km
moonradius =   1738.0;     #% km
sunradius  = 696000.0;     #% km

masssun   = 1.9891e30;
massearth = 5.9742e24;
massmoon  = 7.3483e22;

musun = 1.32712428e11;
mumoon = 4902.799;

