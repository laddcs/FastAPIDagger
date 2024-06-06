class Equation_of_Motion_Class:
    def __init__(self):
        self.k = 1
        self.m = 1

    def equations_of_motion(self, t, x):
        # Harmonic example:
        # x' = x'
        # x'' = -k * x
        # xp[0] = x[1]
        # xp[1] = -self.k * x[0]
        # return xp
        return 17