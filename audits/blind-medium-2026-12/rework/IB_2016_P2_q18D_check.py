import sympy as sp, random, numpy as np
from sympy import LeviCivita as eps
c,E0=sp.symbols('c E0',positive=True); v=sp.symbols('v',real=True)
E=sp.Matrix(sp.symbols('E1:4',real=True)); B=sp.Matrix(sp.symbols('B1:4',real=True)); eta=sp.diag(1,-1,-1,-1)
def T(E,B):
    F=sp.zeros(4)
    for i in range(3):
        F[0,i+1]=-E[i]/c;F[i+1,0]=E[i]/c
        for j in range(3): F[i+1,j+1]=-sum(eps(i,j,k)*B[k] for k in range(3))
    return F
F=T(E,B); Fl=eta*F*eta
D=sp.Matrix(4,4,lambda m,n:sum(eps(m,n,r,s)*Fl[r,s] for r in range(4) for s in range(4))/2)
con=lambda A,C:sp.expand(sum(A[i,j]*C[i,j] for i in range(4) for j in range(4)))
assert sp.simplify(con(Fl,D)+4*E.dot(B)/c)==0
assert sp.simplify(con(Fl,F)-2*(B.dot(B)-E.dot(E)/c**2))==0
g=1/sp.sqrt(1-v**2/c**2); L=sp.eye(4);L[0,0]=L[1,1]=g;L[0,1]=L[1,0]=-g*v/c
z={E[0]:0,B[0]:0}; G=(L*F*L.T).subs(z)
Ep=sp.Matrix([0,g*(E[1]-v*B[2]),g*(E[2]+v*B[1])]);Bp=sp.Matrix([0,g*(B[1]+v*E[2]/c**2),g*(B[2]-v*E[1]/c**2)])
assert sp.simplify(G-T(Ep,Bp))==sp.zeros(4)
# general rotated boosts, numeric invariance of both scalars (c=1)
rng=np.random.default_rng(1)
Fn=sp.lambdify(list(E)+list(B),F.subs(c,1))
for _ in range(20):
    e,b=rng.normal(size=3),rng.normal(size=3); n=rng.normal(size=3);n/=np.linalg.norm(n);be=.9*rng.random();ga=(1-be**2)**-.5
    M=np.eye(4);M[0,0]=ga;M[0,1:]=M[1:,0]=-ga*be*n;M[1:,1:]+=(ga-1)*np.outer(n,n)
    H=M@Fn(*e,*b)@M.T; e2=-H[0,1:];b2=np.array([-H[2,3],H[1,3],-H[1,2]])
    assert abs(e2@b2-e@b)<1e-9 and abs(e2@e2-b2@b2-e@e+b@b)<1e-9
# (d): scan all beta in (-1,1) for parallel fields
def cross(be,th):
    ga=(1-be*be)**-.5;ey,ez,by,bz=1,0,np.cos(th),np.sin(th)
    e=(ga*(ey-be*bz),ga*(ez+be*by));b=(ga*(by+be*ez),ga*(bz-be*ey)); return e[0]*b[1]-e[1]*b[0],e[0]*b[0]+e[1]*b[1]
for th in (0.0,.3,1.0,1.4):
    bs=np.linspace(-.9999,.9999,20001)+1e-7; w=np.array([cross(x,th)[0] for x in bs]); i=np.where(w[:-1]*w[1:]<0)[0]
    assert len(i)==1 and abs(bs[i[0]]-np.tan(th/2))<2e-4 and abs(cross(np.tan(th/2),th)[0])<1e-12 and cross(np.tan(th/2),th)[1]>0
    print("theta",th,"unique root",round(bs[i[0]],4),"tan(theta/2)",round(np.tan(th/2),4))
w=[cross(x,np.pi/2)[0] for x in np.linspace(-.9999,.9999,2001)]; assert min(w)>0
print("theta=pi/2: no |v|<c root; OK")
