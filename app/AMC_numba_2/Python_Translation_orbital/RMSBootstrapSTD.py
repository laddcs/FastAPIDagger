import numpy as np
from sklearn.utils import resample
from scipy.stats import bootstrap


def RMSBootstrapSTD(sample, Num_resample_bootstrap):
    # Mean_sample = np.mean(sample)
    # bootstrap_mean = [np.mean(i) for i in resample(sample, n_samples=Num_resample_bootstrap, replace=True)]
    # Var_estimation_error = np.sum((np.subtract(bootstrap_mean, Mean_sample)**2), axis=0)/Num_resample_bootstrap
    # Acc = np.sqrt(Var_estimation_error)
    
    #------------x-----------
    Mean_sample_x = np.mean(sample[:,0])
    # Mean_sample = np.array([Mean_sample_x,Mean_sample_y,Mean_sample_z])
    # print ("Mean_sample ", str(Mean_sample_x))
    # print('sample before--------: ',sample)
    # sample = (sample,)
    # print('sample after--------: ',sample[1:10,0])
    sam_x = sample[:,0]
    sam_x = (sam_x,)
    # bootstrap_array_x = bootstrap(sample, np.mean, n_resamples=Num_resample_bootstrap, confidence_level=0.94,random_state=None)

    bootstrap_array_x = bootstrap(sam_x, np.mean, n_resamples=Num_resample_bootstrap, confidence_level=0.94,random_state=None)
    Var_estimation_error_x = np.sum((bootstrap_array_x.bootstrap_distribution - Mean_sample_x)**2)/Num_resample_bootstrap
    
    Acc_x = np.sqrt(Var_estimation_error_x)
    
    
    #------------y-----------
    Mean_sample_y = np.mean(sample[:,1])
    sam_y = sample[:,1]
    sam_y = (sam_y,)
    bootstrap_array_y = bootstrap(sam_y, np.mean, n_resamples=Num_resample_bootstrap, confidence_level=0.94,random_state=None)
    
    Var_estimation_error_y = np.sum((bootstrap_array_y.bootstrap_distribution - Mean_sample_y)**2)/Num_resample_bootstrap
    
    Acc_y = np.sqrt(Var_estimation_error_y)
    #------------z-----------
    Mean_sample_z = np.mean(sample[:,2])
    sam_z = sample[:,2]
    sam_z = (sam_z,)
    bootstrap_array_z = bootstrap(sam_z, np.mean, n_resamples=Num_resample_bootstrap, confidence_level=0.94,random_state=None)
    
    Var_estimation_error_z = np.sum((bootstrap_array_z.bootstrap_distribution - Mean_sample_z)**2)/Num_resample_bootstrap
    
    Acc_z = np.sqrt(Var_estimation_error_z)
    
    Acc = np.array([Acc_x,Acc_y,Acc_z])/100000

    return Acc