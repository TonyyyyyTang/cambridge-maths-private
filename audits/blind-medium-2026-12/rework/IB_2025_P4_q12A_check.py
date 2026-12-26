import numpy as np
from scipy.integrate import quad
def L(f,s,breaks,end):
    pts=[0]+[b for b in breaks if 0<b<end]+[end]
    return sum(quad(lambda t:f(t)*np.exp(-s*t),a,b,epsabs=1e-12,limit=200)[0] for a,b in zip(pts,pts[1:]))
# (a) bounded continuous f not vanishing at 0 (jump at alpha)
f=lambda t:np.cos(t)+1/(1+t)
for al in (0,.7,2.3):
    for s in (.8,2):
        e=60/s
        l=L(lambda t:f(t-al) if t>=al else 0,s,[al]+list(np.arange(al+1,e)),e)
        r=np.exp(-al*s)*L(f,s,list(np.arange(1,e)),e); assert abs(l-r)<1e-8
# (b) periodic g with T=1.7, g(0)!=0
T=1.7; g=lambda t:abs(np.sin(np.pi*t/T))+.5*np.cos(2*np.pi*t/T)+.3*np.sin(4*np.pi*t/T)
for s in (.5,1.5):
    l=L(g,s,list(T*np.arange(1,int(60/s/T)+1)),60/s)
    r=L(g,s,[],T)/(1-np.exp(-s*T)); assert abs(l-r)<1e-8
# (c)
h=lambda t:np.sin(t%(2*np.pi)) if t%(2*np.pi)<np.pi else 0.
for s in (.3,1,2.5):
    e=60/s; l=L(h,s,list(np.pi*np.arange(1,int(e/np.pi)+1)),e)
    r=1/((1+s*s)*(1-np.exp(-np.pi*s))); print(s,l,r); assert abs(l-r)<1e-8
print("PASS")
