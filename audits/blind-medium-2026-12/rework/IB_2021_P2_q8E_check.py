from sympy import *
t=symbols('t')
A=Matrix([[-2,-6,-9],[3,7,9],[-1,-2,-2]]);I=eye(3)
assert factor(A.charpoly(t).as_expr())==(t-1)**3
N=A-I
assert not N.is_zero_matrix and (N**2).is_zero_matrix and N.rank()==1
e1=Matrix([1,0,0]); P=Matrix.hstack(N*e1,e1,Matrix([-2,1,0]))
J=Matrix([[1,1,0],[0,1,0],[0,0,1]])
assert P.det()!=0 and P.inv()*A*P==J
# (b)(iii): operator isolating v_i
J2=diag(Matrix([[2,1,0],[0,2,1],[0,0,2]]),Matrix([[5,1],[0,5]]),Matrix([[-1]]))
S=Matrix(6,6,lambda i,j:1 if i<=j else 0)*Matrix(6,6,lambda i,j:1 if i==j else ((i*j)%3-1 if i>j else 0))
assert S.det()!=0
f=S*J2*S.inv(); n=3; E=eye(6)
v=[S*Matrix([1,2,3,0,0,0]),S*Matrix([0,0,0,1,4,0]),S*Matrix([0,0,0,0,0,2])]; al=[2,5,-1]
for i in range(3):
    k=1
    while not ((f-al[i]*E)**k*v[i]).is_zero_matrix:k+=1
    w=(f-al[i]*E)**(k-1)*v[i]; assert not w.is_zero_matrix and f*w==al[i]*w
    g=(f-al[i]*E)**(k-1); c=1
    for j in range(3):
        if j!=i: g=g*(f-al[j]*E)**n; c*=(al[i]-al[j])**n
    for j in range(3): assert g*v[j]==(c*w if j==i else zeros(6,1))
print("PASS: char (t-1)^3, min (t-1)^2, JNF J2(1)+J1(1) with explicit P; isolating operator works")
