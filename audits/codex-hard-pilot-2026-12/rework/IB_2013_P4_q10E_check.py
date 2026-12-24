import sympy as sp
a,b,c,d,x,m=sp.symbols('a b c d x m')
A=sp.Matrix([[a,b],[c,d]])
T=sp.zeros(4)
for k in range(4):
    E=sp.zeros(2); E[k//2,k%2]=1
    R=A*E+E*A
    for l in range(4): T[l,k]=R[l//2,l%2]
t=A.trace();dt=A.det()
assert sp.expand((x*sp.eye(4)-T).det()-(x-t)**2*(x**2-2*t*x+4*dt))==0
print('char poly identity holds for symbolic A')
# approximation: block J_3(5)+J_2(5)+(0), distinct perturbed eigenvalues, conjugated
J=sp.diag(sp.Matrix([[5,1,0],[0,5,1],[0,0,5]]),sp.Matrix([[5,1],[0,5]]),sp.zeros(1))
P=sp.eye(6)+sp.ones(6); 
J1=J+sp.diag(*range(1,7)); assert J1[0,0]==J1[5,5]  # m=1 is an exceptional m: finitely many must be discarded
for k in (2,7,50):
    Jk=J+sp.diag(*[sp.Rational(i+1,k) for i in range(6)])
    assert len(set(Jk[i,i] for i in range(6)))==6 and Jk.is_diagonalizable()
Jm=P*(J+sp.diag(*[(i+1)/m for i in range(6)]))*P.inv()
assert (Jm.applyfunc(lambda e:sp.limit(e,m,sp.oo))-P*J*P.inv()).applyfunc(sp.simplify).is_zero_matrix
print('all passed')
