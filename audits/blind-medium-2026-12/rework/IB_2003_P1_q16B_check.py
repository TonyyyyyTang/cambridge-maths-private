import numpy as np
rng=np.random.default_rng(1)
f=lambda z:((z-1)/(z-1j))**2
g=lambda z:(1-(1-1j)*z)/(z*(z-1-1j))
z=rng.uniform(-1.5,2.5,400000)+1j*rng.uniform(-1.5,2.5,400000)
A=(abs(z)<1)&(abs(z-1-1j)<1)
assert (f(z[A]).real>0).all() and (abs(g(z[A]))<1).all()
assert np.allclose((f(z)-1)/(f(z)+1),g(z))
# onto H and injective: invert on random points of H with the principal root
W=rng.exponential(2,20000)+1j*rng.normal(0,5,20000)
s=-np.sqrt(W); Z=(1j*s-1)/(s-1)        # inverse of s=(z-1)/(z-i)
assert ((abs(Z)<1)&(abs(Z-1-1j)<1)).all() and np.allclose(f(Z),W)
assert np.allclose((1j*(-np.sqrt(f(z[A])))-1)/(-np.sqrt(f(z[A]))-1),z[A])
# boundary arcs go to the imaginary axis / unit circle
t=np.linspace(.01,np.pi/2-.01,200)
for arc in (np.exp(1j*t),1+1j+np.exp(1j*(t+np.pi))):
    assert np.allclose(f(arc).real/abs(f(arc)),0,atol=1e-9) and np.allclose(abs(g(arc)),1)
print("PASS q16B:",A.sum(),"points of A; image, inverse and boundary arcs verified")
