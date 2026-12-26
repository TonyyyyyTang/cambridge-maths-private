import sympy as sp, numpy as np
A=sp.Matrix([[2,4,7],[0,3,-1],[0,0,2],[0,0,1],[0,0,-2]]);b=sp.Matrix([9,-7,3,1,-1])
x=(A.T*A).LUsolve(A.T*b); r=A*x-b
print('x*',list(x),'residual',list(r),'norm',sp.sqrt(r.dot(r)))
assert list(x)==[5,-2,1] and r.dot(r)==2 and A.T*r==sp.zeros(3,1)
u=sp.Matrix([0,0,-1,1,-2]);H=sp.eye(5)-2*u*u.T/u.dot(u)
assert H*H.T==sp.eye(5); print('HA',H*A,'Hb',list(H*b))
assert (H*A)[3:,:]==sp.zeros(2,3) and H*b==b
print(np.linalg.lstsq(np.array(A,float),np.array(b,float).ravel(),rcond=None)[:2])
