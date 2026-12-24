import numpy as np
rng=np.random.default_rng(1); C=lambda *s: rng.normal(size=s)+1j*rng.normal(size=s)
def cr(z): return (z[0]-z[2])*(z[1]-z[3])/((z[0]-z[3])*(z[1]-z[2]))
# (i) images of 4 points of random circles / lines have real cross-ratio (concyclic or collinear)
worst=0
for _ in range(500):
    a,b,c,d=C(4)
    if rng.random()<.5: z=C()+abs(rng.normal())*np.exp(1j*rng.uniform(0,6.28,4))
    else: z=C()+C()*rng.normal(size=4)
    w=(a*z+b)/(c*z+d); k=cr(w); worst=max(worst,abs(k.imag)/abs(k))
print("(i) max |Im cr|/|cr| =",worst); assert worst<1e-6
# (ii) interior -> interior, circle -> circle, involution (onto)
for _ in range(100):
    al=np.sqrt(rng.random())*np.exp(1j*rng.uniform(0,6.28))*.999
    T=lambda z:(z-al)/(np.conj(al)*z-1)
    z=np.sqrt(rng.random(500))*np.exp(1j*rng.uniform(0,6.28,500))
    assert (abs(T(z))<1).all() and np.allclose(T(T(z)),z)
    assert np.allclose(abs(T(np.exp(1j*np.linspace(0,6,50)))),1)
print("(ii) ok")
# (iii)
for c in [.01,.1,.25,.4,.49,.4999]:
    al=(1-np.sqrt(1-4*c*c))/(2*c); T=lambda z:(z-al)/(al*z-1)
    th=np.linspace(0,2*np.pi,400)
    assert np.allclose(abs(T(c+c*np.exp(1j*th))),al) and np.allclose(abs(T(np.exp(1j*th))),1)
    z=rng.uniform(-1,1,20000)+1j*rng.uniform(-1,1,20000)
    inO=(abs(z)<1)&(abs(z-c)>c); w=T(z)
    assert (inO==((abs(w)>al)&(abs(w)<1))).all()
    print("(iii) c=",c,"inner radius",al)
