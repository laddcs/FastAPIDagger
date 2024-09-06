import numpy as np
from Python_Translation.RMSBootstrapSTD import RMSBootstrapSTD
#all identical data
sample = np.ones(100)
Num_resample_bootstrap = 10
Acc = RMSBootstrapSTD(sample, Num_resample_bootstrap)
assert(Acc == 0 )

#all identical data, larger resample
Num_resample_bootstrap = 50
Acc = RMSBootstrapSTD(sample, Num_resample_bootstrap)
assert(Acc == 0 )

#normally distributed data
sample = np.arange(1,101)
Num_resample_bootstrap = 100
Acc = RMSBootstrapSTD(sample, Num_resample_bootstrap)
#assert(Acc == 0 )

print('Finished Bootstrap Mean unit tests')
