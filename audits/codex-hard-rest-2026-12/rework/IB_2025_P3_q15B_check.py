import sympy as sp
from sympy import LeviCivita as eps, Rational as R
Ex,Ey,Ez,Bx,By,Bz=sp.symbols('Ex Ey Ez Bx By Bz',real=True)
c,E0=sp.symbols('c E0',positive=True); v=sp.symbols('v',real=True)
g=sp.diag(1,-1,-1,-1)
# F from potentials: uniform fields phi=-E.x, A=B x r/2
t,x,y,z=X=sp.symbols('t x y z',real=True)
phi=-(Ex*x+Ey*y+Ez*z); A=sp.Matrix([Bx,By,Bz]).cross(sp.Matrix([x,y,z]))/2
Al=[phi/c,-A[0],-A[1],-A[2]]
d=lambda f,m: sp.diff(f,X[m])/(c if m==0 else 1)
F=sp.Matrix(4,4,lambda m,n: sp.expand(d(Al[n],m)-d(Al[m],n)))
print(F)
assert F==sp.Matrix([[0,Ex/c,Ey/c,Ez/c],[-Ex/c,0,-Bz,By],[-Ey/c,Bz,0,-Bx],[-Ez/c,-By,Bx,0]])
dual=lambda F: sp.Matrix(4,4,lambda m,n: R(1,2)*sum(eps(m,n,a,b)*F[a,b] for a in range(4) for b in range(4)))
G=dual(F)
assert G==sp.Matrix([[0,-Bx,-By,-Bz],[Bx,0,Ez/c,-Ey/c],[By,-Ez/c,0,Ex/c],[Bz,Ey/c,-Ex/c,0]])
Fu=g*F*g; Gl=g*G*g
con=lambda P,Q: sum(P[i,j]*Q[i,j] for i in range(4) for j in range(4))
E2=Ex**2+Ey**2+Ez**2;B2=Bx**2+By**2+Bz**2;EB=Ex*Bx+Ey*By+Ez*Bz
assert sp.simplify(con(Fu,F)-2*(B2-E2/c**2))==0
assert sp.simplify(con(Fu,Gl)+4*EB/c)==0
assert sp.simplify(con(G,Gl)+2*(B2-E2/c**2))==0
ga=1/sp.sqrt(1-v**2/c**2)
L=sp.Matrix([[ga,-ga*v/c,0,0],[-ga*v/c,ga,0,0],[0,0,1,0],[0,0,0,1]])
Fp=(L*Fu*L.T).subs({Ex:0,Bx:0})
Ep=[-c*Fp[0,i] for i in (1,2,3)]; Bp=[-Fp[2,3],-Fp[3,1],-Fp[1,2]]
for a,b in zip(Ep+Bp,[0,ga*(Ey-v*Bz),ga*(Ez+v*By),0,ga*(By+v*Ez/c**2),ga*(Bz-v*Ey/c**2)]): assert sp.simplify(a-b)==0
import math
for th in (0.01,0.3,1.0,1.4,1.57):
    b=math.tan(th/2); s={Ey:1.0,Ez:0,By:math.cos(th),Bz:math.sin(th),c:1,v:b}
    e=[float(q.subs(s)) for q in Ep[1:]]; m=[float(q.subs(s)) for q in Bp[1:]]
    mag=math.sqrt(math.cos(th))
    w=[mag*math.cos(th/2),mag*math.sin(th/2)]
    assert max(abs(p-q) for p,q in zip(e+m,w+w))<1e-9, (th,e,m,w)
print("tensor, dual, invariants, field transformation, v=c tan(theta/2), E'=cB'=E0 sqrt(cos)(0,cos,sin)(theta/2): OK")
