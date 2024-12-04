#this qualifies as overkill on unit tests
from  Python_Translation.WithinEpsilon import WithinEpsilon
import sys
#true cases
eps = sys.float_info.epsilon
print(eps)
assert(  WithinEpsilon( 0, 0, eps*10) )
assert(  WithinEpsilon( 1, 1, eps*10) )
assert(  WithinEpsilon( 10, 10, eps*10) )
assert(  WithinEpsilon( 10, 10, 1) )
assert(  WithinEpsilon( 0.75, 1, 0.5) )
assert(  WithinEpsilon( 0.5, 1, 0.5) )

#false cases
assert( not WithinEpsilon( 0, 10, eps*10) )
assert( not WithinEpsilon( 10, 1, eps*10) )
assert( not WithinEpsilon( 10, 11, eps*10) )
assert( not WithinEpsilon( 0, 110, 10) )
assert( not WithinEpsilon( 10, 1000, 10) )
assert( not WithinEpsilon( 750, 1, 100) )

print('Finished within epsilon unit tests')
