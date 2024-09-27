# -*- coding: utf-8 -*-
"""
Created on Tue Jul 16 15:38:02 2024

@author: abhij
"""

import numpy as np 
import matplotlib.pyplot as plt
import pandas as pd

your_data = pd.read_csv("lat_lon_matrix.txt")

print(your_data.head()) 


lat = your_data['lat'].values
lon = your_data['long'].values

fig = plt.figure(figsize=(8, 6), edgecolor='w')
m = Basemap(projection='cyl', resolution=None,
            llcrnrlat=-90, urcrnrlat=90,
            llcrnrlon=-180, urcrnrlon=180, )
draw_map(m)

m.scatter(lon, lat, latlon=True,
          cmap='Reds', alpha=0.5)