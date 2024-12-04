import numpy as np
def WithinEpsilon(value_1, value_2, tolerance):
    if not isinstance(value_1, np.ndarray):
        difference = abs(value_1 - value_2)
        bool_within = (difference <= tolerance)
    else:
        print(value_1,value_2,tolerance)
        difference = abs(value_1 - value_2).any()
        bool_within = (difference <= tolerance)
    return bool_within
