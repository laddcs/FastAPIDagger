# -*- coding: utf-8 -*-
"""
Created on Tue Jun 11 13:08:28 2024

@author: abhij
"""

def find_index():
print()
latitude = float(input("Enter desired latitude (-90 - 90)"))
longitude = float(input("Enter desired longitude(-180 - 180)"))
altitude = float(input(("Enter desitred altitude (200km - 1000km)")))

lat_index_count = 9
long_index_count = 10
alt_index_count = 5

lat_width = 180/lat_index_count
lon_width = 360/long_index_count
alt_width = 800/alt_index_count

index_lat = int((90+latitude)/lat_width)
index_lon = int((180+longitude)/lon_width)
index_alt = int((altitude-200)/alt_width)

print("Your desired value is found at: [" + str(index_alt) + "][" + str(index_lat) + "][" + str(index_lon) + "]")

print()

if name == "main":
find_index()