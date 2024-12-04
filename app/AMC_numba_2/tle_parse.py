# -*- coding: utf-8 -*-
"""
Created on Wed May  8 08:54:30 2024

@author: abhij
"""

import pandas as pd
import csv
# df = pd.read_csv('Starship_tle.txt', skipinitialspace=True)
# df = csv.reader("Starship_tle.txt")
# df.loc[df['Sect'] == '2-2'].to_dict(orient='records')
# print(df.loc[2])
# df.loc[[1],:]
df = open('Starship_tle.txt') 
  
# read the content of the file opened 
content = df.readlines() 

lines = len(content)
# print('Total Number of lines:', lines)
  
# read 10th line from the file 
print("Line 1") 
print(content[lines-2]) 


# print("Sat_num") 
# print(content[lines-2][2:7]) 


# print first 3 lines of file 
print("Line 2") 
print(content[lines-1]) 

 
print("Sat_num: ", content[lines-1][2:7]) 


Inclination = content[lines-1][9:16]
print("Inclination: ", Inclination) 

RAAN = float(content[lines-1][16:25])
print("RAAN: ", RAAN) 

Eccentricity = float(content[lines-1][25:33])/10000000
print("Eccentricity: ", Eccentricity) 


Argument_of_perigee = float(content[lines-1][33:42])
print("Argument of perigee: ", Argument_of_perigee) 


Mean_anomaly = float(content[lines-1][42:51])
print("Mean_anomaly: ", Mean_anomaly) 


Mean_motion = float(content[lines-1][51:63])
print("Mean_motion: ", Mean_motion) 


Revolution_number_at_epoch = (content[lines-1][63:68])
print("Revolution_number_at_epoch: ", Revolution_number_at_epoch) 

Checksum  = int(content[lines-1][68])
print("Checksum : ", Checksum ) 

# Revolution_number_at_epoch = (content[lines-1][63:68])
print("Revolution_number_at_epoch: ", len(content[lines-1][:])) 

