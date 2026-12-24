import sympy as sp
z,w,a,b,c,d,x=sp.symbols('z w a b c d x')
B=[(i,j) for i in range(3) for j in range(3)]
M=sp.zeros(9)
for k,(i,j) in enumerate(B):
    p=sp.Poly(sp.diff(z**i*w**j,z)+sp.diff(z**i*w**j,w),z,w)
    for m,co in p.terms():
        if co!=0: M[B.index(m),k]=co
assert (M**5).is_zero_matrix and not (M**4).is_zero_matrix
dims=[9-(M**k).rank() for k in range(1,6)]
print('dim ker D^k',dims); assert dims==[3,5,7,8,9]
for f in (sp.Integer(1),z-w,(z-w)**2): assert sp.expand(sp.diff(f,z)+sp.diff(f,w))==0
_,J=M.jordan_form()
sizes=[];s=1
for i in range(8):
    if J[i,i+1]==1: s+=1
    else: sizes.append(s); s=1
sizes.append(s); print('Jordan blocks',sorted(sizes)); assert sorted(sizes)==[1,3,5]
A=sp.Matrix([[0,0,0,1],[1,0,0,0],[0,1,0,0],[0,0,1,0]])
C=sp.Matrix([[a,d,c,b],[b,a,d,c],[c,b,a,d],[d,c,b,a]])
assert C==a*sp.eye(4)+b*A+c*A**2+d*A**3
I=sp.I
ev=[a+b+c+d,a-b+c-d,a-c+I*(b-d),a-c-I*(b-d)]
assert sp.expand(C.charpoly(x).as_expr()-sp.prod([x-e for e in ev]))==0
# (c)(i) on a non-diagonalisable matrix, with multiplicity
P=sp.Matrix([[1,2,0],[0,1,1],[1,0,1]]);Q=P*sp.Matrix([[2,1,0],[0,2,0],[0,0,-1]])*P.inv()
g=lambda X,o:X**3-4*X+5*o
assert sp.expand(g(Q,sp.eye(3)).charpoly(x).as_expr()-(x-g(2,1))**2*(x-g(-1,1)))==0
print('all passed')
