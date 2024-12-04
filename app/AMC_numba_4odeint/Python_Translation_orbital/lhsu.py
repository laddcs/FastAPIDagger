import numpy as np

def lhsu(xmin, xmax, nsample):
    if type(xmin) == int:
        xmin = [xmin]
    if type(xmax) == int:
        xmax = [xmax]
    nvar = len(xmin)
    ran = np.random.rand(nsample, nvar)
    s = np.zeros((nsample, nvar))
    for j in range(nvar):
        idx = np.random.permutation(nsample) + 1
        P = (idx - ran[:, j]) / nsample
        s[:, j] = xmin[j] + P * (xmax[j] - xmin[j])
    return s