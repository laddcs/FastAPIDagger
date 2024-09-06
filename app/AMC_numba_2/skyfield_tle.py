# -*- coding: utf-8 -*-
"""
Created on Sun Jun  2 12:21:03 2024

@author: abhij
"""





from skyfield.api import Topos, load
from datetime import datetime
from skyfield.api import EarthSatellite
from skyfield.api import load, wgs84
from datetime import datetime, timezone
from skyfield import api
from skyfield.constants import AU_KM, AU_M
import numpy as np


from pytz import timezone
eastern = timezone('US/Eastern')


    


# myfile = open("Starship_tle_3.txt", "r")
myfile = open("iss.txt", "r")
myline = myfile.readline()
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

hrs = np.linspace(1, 24, 24)
minu = np.linspace(1, 60, 60)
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
mon = float(mon)
daY = float(daY)
hr = float(hrs[i])
min_t = float(minu[j])
sec = float(calc_min)

#----------------------------------------------------------------
satellites = EarthSatellite(line1, line2, 'ISS (ZARYA)')
ts = api.load.timescale()
# print('ts: ', ts)
# t = ts.utc(2024, 5, 30, 1, 18, 30.999)
t = ts.utc(year, mon, daY, hrs[i], minu[j], calc_min)
p = satellites.at(t)
r_ECI = p.position.km
print('r_ECI: ', r_ECI)      #------------eci------------

v_ECI = p.velocity.km_per_s  
print('v_ECI: ', v_ECI )



