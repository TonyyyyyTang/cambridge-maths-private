from sympy import *
A=Matrix([[5,6,-14],[5,4,4],[-5,2,-8],[5,12,-18]]); b=Matrix([1,1,1,0])
Q=Matrix([[5,1,-7],[5,-1,7],[-5,7,1],[5,7,1]])/10; R=Matrix([[10,10,-10],[0,10,-20],[0,0,10]])
assert Q.T*Q==eye(3) and Q*R==A
x=(A.T*A).LUsolve(A.T*b)   # normal equations, independent of QR
assert x==Matrix([-3,9,1])/100
r=A*x-b; assert A.T*r==zeros(3,1) and r.norm()==Rational(3,2)
q4=Matrix([1,1,1,-1])/2; assert Q.T*q4==zeros(3,1) and b.dot(q4)==Rational(3,2) and q4.norm()==1
print("PASS: QR=A, Q^TQ=I, x*=(-3,9,1)/100 from normal equations, residual 3/2")
