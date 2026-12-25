import numpy as np
from scipy.integrate import quad
rng=np.random.default_rng(1); g=9.81;l=3.7;target=np.sqrt(2*np.pi*l/g)
def T(x,y,dx,dy): # parametrised on t in (0,1); t=sin^2(pi s/2) removes end singularities
    F=lambda s:(lambda t:np.hypot(dx(t),dy(t))/np.sqrt(2*g*y(t))*np.pi/2*np.sin(np.pi*s))(np.sin(np.pi*s/2)**2)
    return quad(F,0,1,limit=300)[0]
a=l/2/np.pi;w=2*np.pi
print('cycloid',T(None,lambda t:a*(1-np.cos(w*t)),lambda t:a*w*(1-np.cos(w*t)),lambda t:a*w*np.sin(w*t)),'target',target)
assert abs(T(None,lambda t:a*(1-np.cos(w*t)),lambda t:a*w*(1-np.cos(w*t)),lambda t:a*w*np.sin(w*t))-target)<1e-6
best=9e9
for _ in range(300):
    c=rng.uniform(.1,3);b=rng.uniform(-.8,.8);d=rng.uniform(-.3,1)
    y=lambda t:c*t*(1-t)*(1+b*(2*t-1)+d*t*(1-t))
    dy=lambda t:(y(t+1e-6)-y(t-1e-6))/2e-6
    v=T(None,y,lambda t:l,dy);best=min(best,v)
    ts=np.linspace(0,1,2001);A=y(ts).max()/2
    assert v>=l/2/np.sqrt(g*A)+np.pi*np.sqrt(A/g)-1e-5   # depth bound of the proof
print('best of 300 other curves',best); assert best>target
for A in (.3,2.): assert abs(quad(lambda y:np.sqrt((2*A-y)/y),0,2*A)[0]-np.pi*A)<1e-6
print('all passed')
