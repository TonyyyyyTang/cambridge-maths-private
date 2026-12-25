from fractions import Fraction as F
import math
def ret(p,q,n):   # exact path recursion on Z/3
    v=[F(1),F(0),F(0)]
    for _ in range(n): v=[p*v[(i-1)%3]+q*v[(i+1)%3] for i in range(3)]
    return v[0]
for n in range(40):
    assert ret(F(1,2),F(1,2),n)==F(1,3)+F(2,3)*F(-1,2)**n
    b=1/3+2/3*3**(-n/2)*math.cos(5*math.pi*n/6)
    assert abs(float(ret(F(2,3),F(1,3),n))-b)<1e-13
    assert ret(F(2,3),F(1,3),n)==ret(F(1,3),F(2,3),n)
print("both formulae match exact recursion n=0..39; biased first values",[str(ret(F(2,3),F(1,3),n)) for n in range(7)])
