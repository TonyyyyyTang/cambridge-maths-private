from fractions import Fraction as Q
import random
P=[[Q(1,2),Q(1,4),Q(1,4)],[Q(1,3)]*3,[Q(1),Q(0),Q(0)]]   # N,H,C
v=[Q(0),Q(1),Q(0)]
for n in range(0,61):
    f=Q(3,14)-Q(5,7)*Q(-1,6)**n+(Q(3,2) if n==0 else 0)
    assert v[1]==f,n
    if n==60: print("P^60_HH =",float(v[1]),"exact match with 3/14-(5/7)6^-60; 3/14 =",3/14, "diff",float(v[1]-Q(3,14)))
    v=[sum(v[i]*P[i][j] for i in range(3)) for j in range(3)]
print("all checks passed (n=0..60, exact rational)")
