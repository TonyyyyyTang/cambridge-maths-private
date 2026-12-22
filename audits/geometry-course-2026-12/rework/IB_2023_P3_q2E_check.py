"""Blind audit checks for IB/2023/P3/q2E (hyperbolic area of a triangle; Gauss-Bonnet)."""
import numpy as np, sympy as sp
from scipy.integrate import quad, dblquad
x=sp.symbols('x',real=True); al,be=sp.symbols('alpha beta',positive=True)
y=sp.symbols('y',positive=True); s=sp.symbols('s',positive=True)
assert sp.integrate(1/y**2,(y,s,sp.oo))==1/s
assert sp.simplify(sp.diff(-sp.acos(x),x)-1/sp.sqrt(1-x**2))==0
print("inner integral 1/s and antiderivative -acos: ok -> area = beta-alpha")
for A,B in [(0.3,2.5),(1.0,1.2),(0.01,3.1),(0,np.pi)]:
    v=quad(lambda t:1/np.sqrt(1-t*t),np.cos(B),np.cos(A))[0]
    d=dblquad(lambda w,t:1.0,np.cos(B),np.cos(A),0,lambda t:1/np.sqrt(1-t*t))[0] if 0<A else v  # w=1/y
    print(A,B,"area",v,d,"beta-alpha",B-A); assert abs(v-(B-A))<1e-6 and abs(d-(B-A))<1e-6
# angles at the finite vertices
def ang(u,v): return np.arccos(np.clip(u@v/np.linalg.norm(u)/np.linalg.norm(v),-1,1))
up=np.array([0,1.0])
for A,B in [(0.3,2.5),(1.0,1.2),(2.0,3.0)]:
    assert abs(ang(up,np.array([-np.sin(A),np.cos(A)]))-A)<1e-7
    assert abs(ang(up,np.array([np.sin(B),-np.cos(B)]))-(np.pi-B))<1e-7
print("interior angles alpha, pi-beta: ok")
# general polygons: area = closed integral of dx/y (Green), angles from geodesic tangents
def edge(p,q):
    """return (int dx/y from p to q, unit tangent at p, unit tangent at q reversed)"""
    if abs(p.real-q.real)<1e-12:
        d=np.sign(q.imag-p.imag); return 0.0,np.array([0,d]),np.array([0,-d])
    c=(abs(p)**2-abs(q)**2)/(2*(p.real-q.real)); t0=np.angle(p-c); t1=np.angle(q-c)
    I=quad(lambda t:-np.sin(t)/np.sin(t),t0,t1)[0]
    d=np.sign(t1-t0); T=lambda t:d*np.array([-np.sin(t),np.cos(t)])
    return I,T(t0),-T(t1)
def poly(P):
    n=len(P); E=[edge(P[i],P[(i+1)%n]) for i in range(n)]
    area=sum(e[0] for e in E); tot=0
    for i in range(n):
        o=E[i][1]; back=E[i-1][2]
        tot+=(np.arctan2(back[1],back[0])-np.arctan2(o[1],o[0]))%(2*np.pi)  # interior angle, anticlockwise polygon
    return area,(n-2)*np.pi-tot
tests={"triangle":[0+1j,2+1j,1+3j],"triangle2":[-1+.2j,1.5+.5j,.3+4j],
 "convex quad":[-1+1j,1+1j,1.2+2.5j,-1.1+3j],
 "non-convex quad":[-2+1j,0+2.6j,2+1j,0+6j],
 "non-convex pentagon":[-2+1j,2+1j,2+3j,0+2.5j,-2+3j]}
for k,P in tests.items():
    ar,gb=poly(P); print(k,"area",ar,"(n-2)pi - angles",gb); assert ar>0 and abs(ar-gb)<1e-8
# direct 2D integration of one triangle as a control on the Green formula
def yy(p,q,t):
    c=(abs(p)**2-abs(q)**2)/(2*(p.real-q.real)); return np.sqrt(abs(p-c)**2-(t-c)**2)
p,q,r=0+1j,2+1j,1+3j
D=dblquad(lambda w,t:1/w**2,0,1,lambda t:yy(p,q,t),lambda t:yy(p,r,t))[0]+dblquad(lambda w,t:1/w**2,1,2,lambda t:yy(p,q,t),lambda t:yy(q,r,t))[0]
print("direct dblquad",D,"Gauss-Bonnet",poly([p,q,r])[1]); assert abs(D-poly([p,q,r])[1])<1e-7
print("all checks passed")
