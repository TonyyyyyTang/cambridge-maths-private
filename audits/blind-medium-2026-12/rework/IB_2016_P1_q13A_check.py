import numpy as np
rng=np.random.default_rng(2); n=200000
z=rng.uniform(-30,5,n)+1j*rng.uniform(-15,15,n)
L=z.imag**2<4*(1-z.real); u=np.sqrt(z).real
assert (((u>0)&(u<1))==L).all()                      # (a): inside iff in the strip
# (b)
s=rng.uniform(1e-3,np.pi/2-1e-3,n)+1j*rng.uniform(-6,6,n); w=np.tan(s/2)**2
assert (abs(w)<1).all() and not ((abs(w.imag)<1e-14)&(w.real<=0)).any()
r=np.sqrt(rng.uniform(0,.999,n)); W=r*np.exp(1j*rng.uniform(-np.pi,np.pi,n))
S=2*np.arctan(np.sqrt(W))                             # preimage of arbitrary slit-disc points
assert ((S.real>0)&(S.real<np.pi/2)).all() and np.allclose(np.tan(S/2)**2,W)
assert np.allclose(2*np.arctan(np.sqrt(w)),s,atol=1e-6)   # injective
# (c)
C=lambda z:np.tan(np.pi*np.sqrt(z+0j)/4)**2
inside=abs(C(z))<1
assert inside[L].all()
extra=inside&~L                      # |C|<1 can recur outside the region only by periodicity of tan
assert (u[extra]>3).all(); print("points outside the region with |C|<1:",extra.sum(),"all with Re sqrt z>3")
Z=(4/np.pi*np.arctan(np.sqrt(W)))**2
assert (Z.imag**2<4*(1-Z.real)).all() and np.allclose(C(Z),W)
x=np.linspace(0,60,1000); assert np.allclose(C(-x),-np.tanh(np.pi*np.sqrt(x)/4)**2)
assert np.allclose(C(-x[1:]+1e-10j),C(-x[1:]-1e-10j))  # continuous across the cut
y=np.linspace(-20,20,999); assert np.allclose(abs(C(1-y**2/4+1j*y)),1)
print("PASS q13A: (a) iff, (b) into/onto/1-1, (c) into/onto, cut and parabola verified")
