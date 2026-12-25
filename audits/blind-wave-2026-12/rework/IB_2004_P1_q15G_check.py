"""Gauge of a symmetric convex open set, computed by bisection from membership only."""
import numpy as np
rng=np.random.default_rng(1)
# U1: skew polygon intersected with an ellipse; U2: ellipsoid cut by slabs in R^3
def U1(p): x,y=p; return abs(x+2*y)<1.5 and abs(3*x-y)<2 and x*x+4*y*y<1.1
def U2(p): x,y,z=p; return x*x+2*y*y+5*z*z+x*y<1 and abs(x+y+z)<.9
def gauge(U,p):
    if not np.any(p): return 0.
    lo,hi=0.,1e4
    for _ in range(80):
        m=(lo+hi)/2
        if m>0 and U(p/m): hi=m
        else: lo=m
    return hi
for U,n in((U1,2),(U2,3)):
    for _ in range(1500):
        x,y=rng.normal(size=(2,n)); l=rng.normal()*3
        a,b=gauge(U,x),gauge(U,y)
        assert a>0 and gauge(U,x+y)<=a+b+1e-9
        assert abs(gauge(U,l*x)-abs(l)*a)<1e-8*(1+abs(l)*a)
        z=x*rng.uniform(0,1.2)/a
        assert U(z)==(gauge(U,z)<1)
# necessity of symmetry: gauge of a non-symmetric disc is not even
V=lambda p:(p[0]-.5)**2+p[1]**2<1
print("gauge of off-centre disc at +-e1:",gauge(V,np.array([1.,0])),gauge(V,np.array([-1.,0])))
# Euclidean triangle inequality
for _ in range(5000):
    x,y=rng.normal(size=(2,5)); assert np.linalg.norm(x+y)<=np.linalg.norm(x)+np.linalg.norm(y)+1e-12
print("norm axioms and U={N<1}: all random tests passed")
