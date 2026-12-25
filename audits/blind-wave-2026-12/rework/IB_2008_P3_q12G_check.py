import numpy as np
rng=np.random.default_rng(3)
d=lambda z,w:2*np.arctanh(abs((z-w)/(1-np.conj(w)*z)))
rp=lambda:np.sqrt(rng.random())*np.exp(2j*np.pi*rng.random())*.97
T=lambda z,l,w:w*(z-l)/(np.conj(l)*z-1)
for _ in range(200):
    l,z1,z2=rp(),rp(),rp();w=np.exp(1j*rng.uniform(0,7));m=w*l
    assert abs(T(z1,l,w))<1 and abs(T(T(z1,l,w),m,np.conj(w))-z1)<1e-9
    assert abs(d(T(z1,l,w),T(z2,l,w))-d(z1,z2))<1e-6
    # composite is of the same form
    l2,w2=rp(),np.exp(1j*rng.uniform(0,7));C=lambda z:T(T(z,l,w),l2,w2)
    L=T(l2,m,np.conj(w));W=C(0)/L; assert abs(abs(W)-1)<1e-7 and abs(C(z1)-T(z1,L,W))<1e-7
    # (ii) hyperbolic circle about l is Euclidean
    r=rng.uniform(.2,2);pts=T(np.tanh(r/2)*np.exp(1j*np.linspace(0,6,9)),l,1)
    assert np.allclose(d(pts,l),r)
    A=np.c_[pts.real,pts.imag,np.ones(9)];s=np.linalg.lstsq(A,abs(pts)**2,rcond=None)
    assert abs(A@s[0]-abs(pts)**2).max()<1e-10
# (iii) minimise distance over geodesic, built as an isometric image of the real diameter
for al in (.2,.7,np.pi/3,1.4):
    c=(1-np.sin(al))/np.cos(al)       # claimed foot (c,0)
    t=np.tanh(np.linspace(-9,9,200001)/2)*1j; g=(t+c)/(1+c*t)
    e=np.sort(np.angle([g[0],g[-1]]));assert np.allclose(e,[-al,al],atol=1e-3)
    m=d(g,0).min();print(al,m,2*np.arctanh(c));assert abs(m-2*np.arctanh(c))<1e-6
# (iv) largest inscribed radius: for triangles containing 0 the distance to the nearest side <= bound
b=2*np.arctanh(2-np.sqrt(3));best=0
s=np.linspace(0,1,1501)
for _ in range(6000):
    r=np.tanh(rng.uniform(.3,9,3)/2);th=np.sort(rng.uniform(0,2*np.pi,3))
    if max(np.diff(np.r_[th,th[0]+2*np.pi]))>=np.pi: continue
    V=r*np.exp(1j*th);m=9
    for i in range(3):
        p,q=V[i],V[(i+1)%3];qq=(q-p)/(1-np.conj(p)*q);D=2*np.arctanh(abs(qq))
        x=np.tanh(s*D/2)*qq/abs(qq);x=(x+p)/(1+np.conj(p)*x);m=min(m,d(x,0).min())
    best=max(best,m)
print('largest inscribed radius found',best,'bound',b,'log3/2',np.log(3)/2);assert best<=b+1e-4
print('all passed')
