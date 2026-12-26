import sympy as sp
c,v,u,n,q,mu0=sp.symbols('c v u n q mu0',positive=True)
t,x,y,z=X=sp.symbols('t x y z',real=True)
phi=sp.Function('phi')(*X); A=[sp.Function('A%d'%i)(*X) for i in range(3)]
d=lambda f,m: sp.diff(f,t)/c if m==0 else sp.diff(f,X[m])
E=[-sp.diff(phi,X[i+1])-sp.diff(A[i],t) for i in range(3)]
B=[d(A[2],2)-d(A[1],3), d(A[0],3)-d(A[2],1), d(A[1],1)-d(A[0],2)]
def Fup(E,B,s):  # s=+1: signature (+---); s=-1: (-+++)
    Ex,Ey,Ez=E;Bx,By,Bz=B
    return s*sp.Matrix([[0,-Ex/c,-Ey/c,-Ez/c],[Ex/c,0,-Bz,By],[Ey/c,Bz,0,-Bx],[Ez/c,-By,Bx,0]])
g=1/sp.sqrt(1-v**2/c**2)
L=sp.Matrix([[g,-g*v/c,0,0],[-g*v/c,g,0,0],[0,0,1,0],[0,0,0,1]])
Es=sp.symbols('Ex Ey Ez');Bs=sp.symbols('Bx By Bz')
Ex,Ey,Ez=Es;Bx,By,Bz=Bs
for s in (1,-1):
    eta=s*sp.diag(1,-1,-1,-1)
    Al=eta*sp.Matrix([phi/c]+A)
    F=sp.Matrix(4,4,lambda m,k:d(Al[k],m)-d(Al[m],k))
    print('F^{mu nu} matrix from potential, sig',s,(eta*F*eta-Fup(E,B,s)).applyfunc(sp.simplify)==sp.zeros(4))
    Ep=[Ex,g*(Ey-v*Bz),g*(Ez+v*By)];Bp=[Bx,g*(By+v*Ez/c**2),g*(Bz-v*Ey/c**2)]
    print('transformation laws, sig',s,(L*Fup(Es,Bs,s)*L.T-Fup(Ep,Bp,s)).applyfunc(sp.simplify)==sp.zeros(4))
r2=y**2+z**2
Bw=[0,-mu0*n*q*u*z/(sp.pi*r2),mu0*n*q*u*y/(sp.pi*r2)]
# wire field by direct Biot-Savart at a sample point, I=2nqu
X0=sp.symbols('X0',real=True)
I=2*n*q*u; bs=mu0*I/(4*sp.pi)*sp.integrate((r2+X0**2)**sp.Rational(-3,2),(X0,-sp.oo,sp.oo))
print('Biot-Savart', sp.simplify(bs.subs({y:3,z:4})*3-Bw[2].subs({y:3,z:4}))==0)
Ey1=-g*v*Bw[2]; Ez1=g*v*Bw[1]
# independent: charge densities in S' from velocity addition and proper densities
gm=lambda w:1/sp.sqrt(1-w**2/c**2)
up=(u-v)/(1-u*v/c**2); um=(-u-v)/(1+u*v/c**2)
lam=q*n/gm(u)*(gm(up)-gm(um)); eps0=1/(mu0*c**2)
val={c:1,u:sp.Rational(3,5),v:sp.Rational(1,3),n:2,q:5,mu0:7,y:3,z:4}
print("E' Gauss vs boost", sp.simplify((lam*y/(2*sp.pi*eps0*r2)-Ey1).subs(val))==0, sp.simplify((lam*z/(2*sp.pi*eps0*r2)-Ez1).subs(val))==0)
print("lambda'=-2 g nquv/c^2", sp.simplify((lam+2*g*n*q*u*v/c**2).subs(val))==0)
