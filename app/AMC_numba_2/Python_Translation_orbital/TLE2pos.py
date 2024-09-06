# -*- coding: utf-8 -*-
"""
Created on Sun Jun  2 00:54:06 2024

@author: abhij
"""

# -*- coding: utf-8 -*-
"""
Created on Tue May 28 19:44:06 2024

@author: abhij
"""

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
    
    # df = open('Starship_tle_3.txt') 
    
    # content = df.readlines(10) 
    
    
    myfile = open("Starship_tle_3.txt", "r")
    myline = myfile.readline()
    lines = len(myline)
    print('len: ', lines)
    line_no = 0
    
        
    for line in myfile:
        if not line.strip():
            continue
        # print('line_no ', line_no)
        if (line_no == 1):
            # print(line)
            line1 = line
        if (line_no == 2):
            # print(line)
            line2 = line
        line_no = line_no + 1
    myfile.close() 
    
    # lines = len(content)
    # print('v: ', content)
    
    satellites = EarthSatellite(line1, line2, 'ISS (ZARYA)')
    
    
    ts = api.load.timescale()
    # print('ts: ', ts)
    t = ts.utc(2024, 5, 30, 1, 18, 30.999)
    p = satellites.at(t)
    r_ECI = p.position.km
    # print('x: ', rr)      #------------eci------------
    
    v_ECI = p.velocity.km_per_s  
    # print('v: ', v)
    
    return r_ECI, v_ECI

