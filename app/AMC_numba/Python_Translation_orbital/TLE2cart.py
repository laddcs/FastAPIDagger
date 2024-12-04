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
import os

from pytz import timezone
eastern = timezone('US/Eastern')



def TLE_to_ECI(tle_file):
    # myfile = open("iss.txt", "r")
    # myfile = open("iss.txt")
    # myfile = open("Starship_launch_4.txt")
    #myfile = open("GOES.txt")
    # myfile = open("GOES_payload.txt")
    script_dir = os.path.dirname(__file__)
    # Define the full path to tle_input.txt
    tle_input_path = os.path.join(script_dir, tle_file)

    myfile = open(tle_input_path)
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
    
    #-------------------------------Time_calculation-------------------------------
    
    time_decimal = line1[23:32]
    time_decimal = '0' + time_decimal
    print("time_decimal : ", time_decimal)
    
    time_decimal = float(time_decimal)
    
    sec = (time_decimal*8.64e+7)/1000
    print('-------sec-------', sec)
    
    hrs = np.linspace(0, 24, 24)
    minu = np.linspace(0, 60, 60)
    for i in range(0,len(hrs)):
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
    # print('r_ECI: ', r_ECI)      #------------eci------------
    
    v_ECI = p.velocity.km_per_s  
    # print('v_ECI: ', v_ECI )
    
    return r_ECI, v_ECI, year, month, day, hours, minutes, seconds









