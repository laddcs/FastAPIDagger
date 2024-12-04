# -*- coding: utf-8 -*-
"""
Created on Wed May 15 16:59:22 2024

@author: abhij
"""

import numpy as np

def kep_elements():
    df = open('Starship_tle.txt') 
  
# read the content of the file opened 
    content = df.readlines() 

    lines = len(content)
# print('Total Number of lines:', lines)
  


 
    #----Extracted_Values------

    Inclination = float(content[lines-1][9:16])
    RAAN = float(content[lines-1][16:25])
    Eccentricity = float(content[lines-1][25:33])/10000000
    Argument_of_perigee = float(content[lines-1][33:42])
    Mean_anomaly = float(content[lines-1][42:51])
    Mean_motion = float(content[lines-1][51:63])
    Revolution_number_at_epoch = (content[lines-1][63:68])
    
    #-----------Eccentric_anamoly------------
    # print("Mean_anomaly", Mean_anomaly)
    Mean_anomaly_rad = Mean_anomaly*(np.pi/180)
    
    
    # Eccentric_anamoly = []
    # Eccentric_anamoly.append([Mean_anomaly_rad])
    
    
    # for i in range(1,10000):
    #     # print("Eccentric_anamoly [i-1]", Eccentric_anamoly[i-1])
    #     Eccentric_anamoly.append(Mean_anomaly_rad + Eccentricity*np.sin(Eccentric_anamoly[i-1]));
        
    #     if (abs( (Eccentric_anamoly[i] - Eccentric_anamoly[i-1])/Eccentric_anamoly[i] ) < 1e-9):
    #         break

    # print("Eccentric_anamoly for", Eccentric_anamoly[-1])
        
    Ecc_anamoly = []
    Ecc_anamoly.append([Mean_anomaly_rad])
    count = 1
    while (count < 1000):
        Ecc_anamoly.append(Mean_anomaly_rad + Eccentricity*np.sin(Ecc_anamoly[count-1]));
        if (abs( (Ecc_anamoly[count] - Ecc_anamoly[count-1])/Ecc_anamoly[count] ) < 1e-12):
            break
        count = count + 1
    
    Eccentric_anamoly_rad = Ecc_anamoly[-1]
    # print("Eccentric_anamoly while", Eccentric_anamoly_rad)
    
    
    Eccentric_anamoly = Eccentric_anamoly_rad*(180/np.pi);

        
        
    
    True_anomaly_rad = Mean_anomaly_rad + \
              2*Eccentricity*np.sin(Mean_anomaly_rad) + \
              (5/4)*(Eccentricity**2)*np.sin(2*Mean_anomaly_rad) + \
              ((pow(Eccentricity,3))/12)*(13*np.sin(3*Mean_anomaly_rad) - 3*np.sin(Mean_anomaly_rad)) + \
              ((pow(Eccentricity,3))/12)*(103*np.sin(4*Mean_anomaly_rad) - 44*np.sin(2*Mean_anomaly_rad)) + \
              (pow(Eccentricity,5)/960)*(1097*np.sin(5*Mean_anomaly_rad) - 645*np.sin(3*Mean_anomaly_rad) + 50*np.sin(Mean_anomaly_rad)) + \
              (pow(Eccentricity,6)/960)*(1223*np.sin(6*Mean_anomaly_rad) - \
              902*np.sin(4*Mean_anomaly_rad) + \
              85*np.sin(2*Mean_anomaly_rad));
    # print('True_anomaly_rad ', True_anomaly_rad)
    
    True_anomaly = True_anomaly_rad*(180/np.pi)
    
    #--------------a---------------
    nd = Mean_motion*(1/86400)*2*np.pi;

    Time_period = 2*np.pi*nd;
    
    mu = 3.986004418*1e5
    
    # a = ( mu / (nd**2) ).^(1/3)
    a = pow(mu/(nd**2),1/3)
    
    # print("a ", a)
    
    p = a*(1 - Eccentricity**2);
    
    radius = p/(1 + Eccentricity*np.cos(True_anomaly_rad));
    # print("radius ", radius)
    
    Theta = True_anomaly + Argument_of_perigee;

    cO = np.cos(np.deg2rad(RAAN))
    cT = np.cos(np.deg2rad(Theta));
    cI = np.cos(np.deg2rad(Inclination));
    cw = np.cos(np.deg2rad(Argument_of_perigee));

    sO = np.sin(np.deg2rad(RAAN));
    sT = np.sin(np.deg2rad(Theta));
    sI = np.sin(np.deg2rad(Inclination));
    sw = np.sin(np.deg2rad(Argument_of_perigee));
    
    R_OI = [[cw*cO - sw*cI*sO,   cw*sO + sw*cI*cO, sw*sI],
       [-(sw*cO + cw*cI*sO), (cw*cI*cO - sw*sO), cw*sI],
                     [sI*sO,             -sI*cO,    cI]]
    
    r_O = [radius*np.cos(True_anomaly_rad), radius*np.sin(True_anomaly_rad), 0];

    r_I = np.dot(np.transpose(R_OI),r_O);
    
    # print("r_I ", r_I)
    
    
    h = np.sqrt(p*mu);
    # print("h/p ", h/p)
    v_O = (h/p)*np.array([-np.sin(True_anomaly_rad), (Eccentricity + np.cos(True_anomaly_rad)), 0]);
    v_I = np.dot(np.transpose(R_OI),v_O);
    # print("v_I ", v_I)
        
    return Inclination, RAAN, Eccentricity, Argument_of_perigee, Mean_anomaly, Mean_motion, r_I, v_I



