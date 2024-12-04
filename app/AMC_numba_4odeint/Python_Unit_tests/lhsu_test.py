import numpy as np
import sys

from Python_Translation.lhsu import lhsu
# 1 dimensional case
xmin = 0
xmax = 10
nsample = 1000

output = lhsu(xmin, xmax, nsample)  # replace with appropriate Python function
assert np.all(output > xmin)
assert np.all(output < xmax)
assert output.shape[0] == nsample
print("pass test1")
# 2 dimensional case
num_dim = 2
xmin = [0, 1]
xmax = [10, 11]
nsample = 1000

output = lhsu(xmin, xmax, nsample)  # replace with appropriate Python function
for j in range(num_dim):
    assert np.all(output[:, j] > xmin[j])
    assert np.all(output[:, j] < xmax[j])
assert output.shape[0] == nsample

# 3-10 dimensional case
for num_dim in range(3, 11):
    xmin = np.random.randint(-100, 0, (num_dim, 1))
    xmax = np.random.randint(0, 100, (num_dim, 1))
    nsample = 10

    output = lhsu(xmin, xmax, nsample)  # replace with appropriate Python function
    for j in range(num_dim):
        assert np.all(output[:, j] > xmin[j])
        assert np.all(output[:, j] < xmax[j])
    assert output.shape[0] == nsample

print('Finished lhsu tests')