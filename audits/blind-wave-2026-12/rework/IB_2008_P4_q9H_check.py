from fractions import Fraction as F
import sympy as sp
R=sp.Rational; h=R(1,2);q=R(1,4)
P=sp.Matrix([[0,h,q,0,q,0,0],[R(1,3),0,h,0,0,R(1,6),0],[0,0,0,1,0,0,0],[0,0,1,0,0,0,0],[0,0,0,0,0,1,0],[0,0,0,0,0,0,1],[0,0,0,0,h,0,h]])
assert all(sum(P.row(i))==1 for i in range(7))
import numpy as np
A=np.array(P.tolist(),dtype=float)
E=np.linalg.matrix_power(A,400); O=E@A
print('even limit\n',E.round(6)); print('odd limit\n',O.round(6))
c=[1/4,1/4,1/2]; N=None
claim_even=np.zeros((7,7)); claim_odd=np.zeros((7,7))
for M in (claim_even,claim_odd):
    for i,w in zip(range(7),[2/5,3/10,0,0,1,1,1]): M[i,4:]=[w*x for x in c]
    M[0,2]=M[0,3]=3/10
claim_even[1,2:4]=[1/10,3/5]; claim_odd[1,2:4]=[3/5,1/10]
claim_even[2,2]=claim_even[3,3]=1; claim_odd[2,3]=claim_odd[3,2]=1
assert np.allclose(E,claim_even) and np.allclose(O,claim_odd)
print('no limit at (i,j):',[(i+1,j+1) for i in range(7) for j in range(7) if abs(E[i,j]-O[i,j])>1e-9])
