import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.optimize import fsolve
rng=np.random.default_rng(1)
# (a) Cayley map pulls back g_disc to g_h; matrix of conjugated isometry
x,a,b,c,d=sp.symbols('x a b c d',real=True); y=sp.symbols('y',positive=True)
z=x+sp.I*y; phi=(z-sp.I)/(z+sp.I); dphi=2*sp.I/(z+sp.I)**2
f=4*sp.Abs(dphi)**2/(1-sp.Abs(phi)**2)**2
for _ in range(5):
    X,Y=rng.normal(),abs(rng.normal())+.1
    assert abs(sp.N(f.subs({x:X,y:Y}))-1/Y**2)<1e-9/Y**2
C=sp.Matrix([[1,-sp.I],[1,sp.I]]); G=sp.Matrix([[a,b],[c,d]])
M=(C*G*C.inv()).applyfunc(sp.expand)
S=sp.Matrix([[a+d+sp.I*(b-c),a-d-sp.I*(b+c)],[a-d+sp.I*(b+c),a+d-sp.I*(b-c)]])/2
assert (M-S).applyfunc(sp.simplify)==sp.zeros(2); assert sp.simplify(S.det()-(a*d-b*c))==0
print('Cayley isometry and SU(1,1) matrix OK')
# (b) ideal triangle
print('ideal area by 2D integral', quad(lambda t:1/np.sqrt(1-t*t),-1,1)[0], np.pi)
# geodesic data in the half-plane
def geo(p,q):
    if abs(p.real-q.real)<1e-12: return None
    m=(abs(p)**2-abs(q)**2)/(2*(p.real-q.real)); return m,abs(p-m)
def tang(p,q): # unit tangent at p towards q via disc model centred at p
    w=(q-p)/(q-p.conjugate()) ; return w/abs(w)
def angle(p,q,r): return abs(np.angle(tang(p,q)/tang(p,r)))
def side(p,q): # integral of dx/y along the geodesic p->q
    g=geo(p,q)
    if g is None: return 0
    m,r=g; t0,t1=np.angle(p-m),np.angle(q-m)
    return quad(lambda t:(-r*np.sin(t))/(r*np.sin(t)),t0,t1)[0]
def area(A,B,C): return abs(side(A,B)+side(B,C)+side(C,A)) # Green: d(dx/y)=dx dy/y^2
def rp(): return complex(rng.normal(),np.exp(rng.normal()))
for _ in range(200):
    A,B,Cc=rp(),rp(),rp()
    s=angle(A,B,Cc)+angle(B,A,Cc)+angle(Cc,A,B)
    assert abs(area(A,B,Cc)-(np.pi-s))<1e-6,(A,B,Cc)
# independent Monte Carlo for one triangle (Green not used)
A,B,Cc=0+1j,1.2+0.8j,0.5+2.2j
def inside(P):
    # disc centred at each vertex: P within the angular sector there
    ok=np.ones(P.shape,bool)
    for p,q,r in((A,B,Cc),(B,Cc,A),(Cc,A,B)):
        w=(P-p)/(P-np.conj(p)); u=np.angle(w/tang(p,q)); v=np.angle(tang(p,r)/tang(p,q))
        ok&=(u*np.sign(v)>=0)&(abs(u)<=abs(v))
    return ok
N=4_000_000; X=rng.uniform(-.5,2,N);Y=rng.uniform(.3,3,N)
print('Monte Carlo area',(inside(X+1j*Y)/Y**2).mean()*2.5*2.7,'defect',np.pi-angle(A,B,Cc)-angle(B,A,Cc)-angle(Cc,A,B))
# rigidity: A=i, B=i e^t, ray AC fixed: angles beta,gamma determine (t,s) uniquely
def pt(al,s): # point at distance s from i, clockwise angle al from upward direction
    w=np.tanh(s/2)*np.exp(-1j*al); # Cayley: up at i <-> direction +1 in disc
    return 1j*(1+w)/(1-w)
al,be,ga=.6,.9,1.1
def F(v):
    t,s=np.abs(v)+1e-9; B=1j*np.exp(t);P=pt(al,s); return [angle(B,1j,P)-be,angle(P,1j,B)-ga]
sols=set()
for _ in range(60):
    v,i,ok,_m=fsolve(F,rng.uniform(.2,3,2),full_output=True)
    if ok==1 and np.max(np.abs(F(v)))<1e-9: sols.add(tuple(np.round(np.abs(v),6)))
print('solutions (t,s):',sols); assert len(sols)==1
t,s=sols.pop(); assert abs(np.cosh(t)-(np.cos(ga)+np.cos(al)*np.cos(be))/(np.sin(al)*np.sin(be)))<1e-4
# orientation obstruction: the SL2(R) map fixing i and direction A->B sends C to C, not to its mirror image
P=pt(al,s); print('C =',P,' mirror C =',-P.conjugate(),'-> scalene mirror images not SL2(R)-equivalent')
assert abs(P+P.conjugate())>.1
print('ALL OK')
