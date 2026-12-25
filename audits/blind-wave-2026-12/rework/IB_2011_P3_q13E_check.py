import numpy as np
X,W=np.polynomial.legendre.leggauss(60)
def seg(f,a,b,pieces=1):
    s=0; P=np.linspace(0,1,pieces+1)
    for u,v in zip(P[:-1],P[1:]):
        p,q=a+(b-a)*u,a+(b-a)*v; s+=(q-p)/2*(W*f((p+q)/2+(q-p)/2*X)).sum()
    return s
def rect(f,x0,x1,y0,y1):   # vertical sides split at the real axis
    def V(x,u,v): return seg(f,x+1j*u,x+1j*v) if u*v>=0 else seg(f,x+1j*u,x+0j)+seg(f,x+0j,x+1j*v)
    return seg(f,x0+1j*y0,x1+1j*y0,8)+V(x1,y0,y1)+seg(f,x1+1j*y1,x0+1j*y1,8)+V(x0,y1,y0)
def reflect(F): return lambda z: np.where(z.imag>=0,F(z),np.conj(F(np.conj(z))))
# F is evaluated only on the closed upper half plane
F=lambda z: z**3*np.exp(-z*z/9)+np.cos(z)-2*z
f=reflect(F); rng=np.random.default_rng(5); m=0
for _ in range(200):
    x0,x1=np.sort(rng.uniform(-2,2,2)); y0,y1=-rng.uniform(.1,1.5),rng.uniform(.1,1.5)
    m=max(m,abs(rect(f,x0,x1,y0,y1)))
assert m<1e-10; print('max |rectangle integral| of reflected f across R:',m)
# F not real on R: reflection is discontinuous and the conclusion fails
g=reflect(lambda z:1j*np.ones_like(z)); v=rect(g,0,1,-1,1); assert abs(v+2j)<1e-10 or abs(v-2j)<1e-10
print('F=i (not real on R): rectangle integral =',v)
# primitive by horizontal-then-vertical path has derivative f in every direction
def G(z): return seg(f,0j,z.real+0j,6)+seg(f,z.real+0j,z,6)
e=0
for z in (0.7+0j,-1.1+0.4j,0.3-0.8j):
    for h in (1e-5,1e-5j,1e-5*(1+1j)): e=max(e,abs((G(z+h)-G(z-h))/(2*h)-f(np.array(z))))
assert e<1e-7; print('max |G\'-f| in directions 1, i, 1+i:',e)
