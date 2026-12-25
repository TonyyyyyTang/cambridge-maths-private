import sympy as sp
l=sp.symbols('lambda'); R=sp.Rational; s=sp.sqrt
H4=sp.Matrix(4,4,lambda i,j:R(1,i+j+1)); H4[3,3]=l; H3=H4[:3,:3]
G=sp.Matrix([[1,0,0,0],[R(1,2),1/(2*s(3)),0,0],[R(1,3),1/(2*s(3)),1/(6*s(5)),0],[R(1,4),3*s(3)/20,s(5)/20,s(l-R(57,400))]])
assert sp.simplify(G*G.T-H4)==sp.zeros(4) and sp.simplify(G[:3,:3]*G[:3,:3].T-H3)==sp.zeros(3)
L=sp.Matrix([[1,0,0,0],[R(1,2),1,0,0],[R(1,3),1,1,0],[R(1,4),R(9,10),R(3,2),1]]); D=sp.diag(1,R(1,12),R(1,180),l-R(57,400))
assert sp.simplify(L*D*L.T-H4)==sp.zeros(4)
print("det H4 =",sp.factor(H4.det())," minors:",[H4[:k,:k].det() for k in (1,2,3)])
v=sp.Matrix([R(-1,20),R(3,5),R(-3,2),1]); print("H4(57/400) v =",(H4.subs(l,R(57,400))*v).T)
import mpmath as mp; mp.mp.dps=30
for val in (R(57,400)-R(1,10**6),R(57,400),R(1,7)):
    M=mp.matrix(4,4)
    for i in range(4):
        for j in range(4): e=H4[i,j].subs(l,val); M[i,j]=mp.mpf(e.p)/e.q
    print(val,"smallest eigenvalue",mp.nstr(min(mp.eigsy(M,eigvals_only=True)),8))
assert R(1,7)-R(57,400)==R(1,2800); print("PASS")
