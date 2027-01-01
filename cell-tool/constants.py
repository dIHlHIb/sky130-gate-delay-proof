if not __debug__: raise RuntimeError('run without -O')
from fractions import Fraction as F
from math import factorial
def series(z,n):
    low=sum(2*z**k/k for k in range(1,n+1,2))
    return low,low+2*z**(n+2)/((n+2)*(1-z*z))
a,b=series(F(1,3),49)
assert F(float.fromhex('0x1.62e42fefa39efp-1'))<a<=b<F(float.fromhex('0x1.62e42fefa39f0p-1'))
assert 2*F(3,8)**18/factorial(18)<F(1e-22)
assert F(3,16)**30/31/(1-F(3,16)**2)<F(1e-22)
assert 2*F(1,2)**17/factorial(17)<F(1e-19)
assert 2*F(1,3)**37/37/(1-F(1,3)**2)<F(2e-19)
assert F(1,3)**36/37/(1-F(1,3)**2)<F(1e-18)
print('both sets of remainder bounds and binary ln2 endpoints OK')
