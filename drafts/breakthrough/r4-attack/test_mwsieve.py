"""Soundness checks of mwsieve.py: quotients carrying a genuine point that satisfies their congruence conditions must SURVIVE.
(2,3,275): 2*2^4 + 3*3^4 = 275, 2|x, 3|y -> Q1 must survive.  (1,1,17): 1 + 2^4 = 17 -> Q1 (no bad condition) must survive.
(5,1,?) built the same way; and a Q2/Q3 case: C u^4 - A with p|C dividing z."""
import sys; sys.path.insert(0, '.')
from mwsieve import try_quotient
from math import gcd
from fractions import Fraction
cases = [((2, 3, 275), 'Q1'), ((1, 1, 17), 'Q1')]
# Q3 genuine: C z^4 - B y^4 = A x^4 with p|C => p|z, p|B => p|y:  C=2,z=2: 32 - B y^4 = A x^4, B=3,y=1 ... need 3|y: y=3 too big; B=1,y=1: 31 = A x^4 -> A=31, x=1
cases.append(((2, -1, 31), 'Q3 of (31,1,2)'))
for q, name in cases:
    res = try_quotient(*q); print(name, q, res); assert res != 'EMPTY', 'UNSOUND'
print('ok')
