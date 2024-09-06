# -*- coding: utf-8 -*-
"""
Created on Fri May  3 17:45:18 2024

@author: abhij
"""

import numpy as np
from sklearn.utils import resample
from scipy.stats import bootstrap


def RMSBootstrapSTD_new(sample, Num_resample_bootstrap):
    Mean_sample = np.mean(sample)
    bootstrap_mean = [np.mean(i) for i in resample(sample, n_samples=Num_resample_bootstrap, replace=True)]
    Var_estimation_error = np.sum((np.subtract(bootstrap_mean, Mean_sample)**2), axis=0)/Num_resample_bootstrap
    Acc = np.sqrt(Var_estimation_error)
    
    
    
    
    sample = (sample,)
    bootstrap_array = bootstrap(sample, np.mean, n_resamples=Num_resample_bootstrap, confidence_level=0.94,random_state=None)
    
    Var_estimation_error = np.sum((bootstrap_array.bootstrap_distribution - Mean_sample)**2)/Num_resample_bootstrap
    
    Acc = np.sqrt(Var_estimation_error)

    return Acc









# print('rng', rng)
# sample = (sample,)
# res = bootstrap(sample, np.mean, n_resamples=Num_resample_bootstrap, confidence_level=0.94,random_state=None)
# # print('res', res.bootstrap_distribution)
# print('mean_bootstat', np.mean(res.bootstrap_distribution))


# np.set_printoptions(threshold=np.inf)
# aa = (res.bootstrap_distribution - Mean_sample)**2
# # print('aa----', aa)
# print('np.sum(aa)----', np.sum(aa))
# Var_estimation_error1 = np.sum(aa)/Num_resample_bootstrap
# print('Var_estimation_error1', Var_estimation_error1)

# # Var_estimation_error1 = np.sum((np.subtract(res.bootstrap_distribution, Mean_sample)**2), axis=0)/Num_resample_bootstrap
# Acc_strp = np.sqrt(Var_estimation_error1)
# print('Acc_strp',Acc_strp)
