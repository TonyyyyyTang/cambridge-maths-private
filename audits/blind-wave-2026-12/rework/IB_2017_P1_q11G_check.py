import numpy as np
# (i) sin(x^2): gap ->0 but difference stays 1
n=np.array([10,1e3,1e5,1e7])
x,y=np.sqrt(2*np.pi*n),np.sqrt(2*np.pi*n+np.pi/2)
gap=(np.pi/2)/(x+y); print("gaps",gap,"diffs",np.sin(y**2)-np.sin(x**2))
assert np.all(np.diff(gap)<0) and gap[-1]<2e-4 and np.allclose(np.sin(y**2)-np.sin(x**2),1,atol=1e-6)
# (iii) truncation of the non-uniformly-continuous f=x sin(x^2)
f=lambda x:x*np.sin(x*x); fn=lambda x,n:f(np.clip(x,-n,n))
X=np.linspace(-30,30,600001)
for N in (3,6):
    osc=[np.abs(fn(X+d,N)-fn(X,N)).max() for d in(1e-2,1e-3,1e-4)]
    print("n=",N,"modulus",osc); assert osc[2]<osc[1]<osc[0] and osc[2]<(1+2*N*N)*1.01e-4
P=np.array([-2.5,0.3,7.7]); assert np.array_equal(fn(P,8),f(P)); print("PASS")
