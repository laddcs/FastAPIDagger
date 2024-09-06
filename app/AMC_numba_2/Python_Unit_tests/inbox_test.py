import numpy as np
from Python_Translation.simAnneal.inbox import inbox
# All are within bounds
test_vector = np.array([0, 0, 0, 0])
limits = np.array([[-1, 1], [-1, 1], [-1, 1], [-1, 1]])
output = inbox(limits, test_vector)
assert output == 1

# Fail on last element
test_vector = np.array([0, 0, 0, 5])
limits = np.array([[-1, 1], [-1, 1], [-1, 1], [-1, 1]])
output = inbox(limits, test_vector)
assert output == 0

# Fail on first element
test_vector = np.array([1.1, 0, 0, 0])
limits = np.array([[-1, 1], [-1, 1], [-1, 1], [-1, 1]])
output = inbox(limits, test_vector)
assert output == 0

# Variable bounds and values and passes
test_vector = np.array([1.1, 10, 0, -2])
limits = np.array([[-1, 2], [-1, 100], [-1, 1], [-3, 1]])
output = inbox(limits, test_vector)
assert output == 1

# Variable bounds and values and fails
test_vector = np.array([1.1, 10, 0, -2])
limits = np.array([[-1, 2], [-1, 100], [0.5, 1], [-3, 1]])
output = inbox(limits, test_vector)
assert output == 0

print("Finished inbox unit tests")