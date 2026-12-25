import numpy as np
from scipy.integrate import quad
mu0I,a,R=1.3,.7,2.1
B=lambda r:np.cross([0,0,1.],r)*mu0I/2/np.pi/(r[0]**2+r[1]**2)
def emf(y0,vel): # integral of (v x B).dl round loop, up near side, out along top, down far side, in along bottom
    c=[np.array([0,y0+s*a,z*a]) for s,z in((-1,-1),(-1,1),(1,1),(1,-1),(-1,-1))]
    return sum(quad(lambda t:np.dot(np.cross(vel,B(p+t*(q-p))),q-p),0,1)[0] for p,q in zip(c,c[1:]))
flux=lambda y0:quad(lambda y:-B(np.array([0,y,0.]))[0]*2*a,y0-a,y0+a)[0]  # normal -x
v,u=.9,1.7
for Y in (.9,1.5,4.):
    F=2*mu0I*a*a*v/np.pi/(Y*Y-a*a); h=1e-4
    print(Y,'I=',F/R,emf(Y,[0,v,0])/R,-(flux(Y+h)-flux(Y-h))/(2*h)*v/R,'z-motion',emf(Y,[0,0,u]))
    assert abs(emf(Y,[0,v,0])-F)<1e-9 and abs(-(flux(Y+h)-flux(Y-h))/(2*h)*v-F)<1e-4*F and abs(emf(Y,[0,0,u]))<1e-12
# circulation of the traversal used is right-handed about -x
c=[np.array([0,s,z]) for s,z in((-1,-1),(-1,1),(1,1),(1,-1),(-1,-1))]
print('orientation (area vector x)',sum(np.cross(p,q)[0] for p,q in zip(c,c[1:]))/2)
print('all passed')
