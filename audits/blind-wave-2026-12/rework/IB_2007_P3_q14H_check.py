import numpy as np
def f(z,K):
    z=np.atleast_1d(np.asarray(z,complex)); r=np.arange(-K,K+1); a,b=np.meshgrid(r,r); w=(a+1j*b).ravel(); w=w[w!=0]
    return np.array([1/v**2+np.sum(1/(v-w)**2-1/w**2) for v in z])
rng=np.random.default_rng(2); z=rng.uniform(-.9,.9,20)+1j*rng.uniform(-.9,.9,20)
prev=None
for K in (50,200,800):
    F=f(z,K); e=max(abs(f(z+1,K)-F).max(),abs(f(z+1j,K)-F).max()); print("K",K,"periodicity defect %.2e"%e, "evenness %.1e"%abs(f(-z,K)-F).max())
    assert prev is None or e<prev; prev=e
assert prev<1e-2
# termwise bound |1/(z-w)^2-1/w^2| <= 10R/|w|^3 for |z|<=R, |w|>=2R
R=1.7; zz=R*np.sqrt(rng.uniform(size=200000))*np.exp(2j*np.pi*rng.uniform(size=200000)); w=2*R*(1+rng.exponential(size=200000))*np.exp(2j*np.pi*rng.uniform(size=200000))
assert (abs(1/(zz-w)**2-1/w**2)<=10*R/abs(w)**3).all(); print("termwise bound ok")
# zeros minus poles in shifted square via winding number; and with f-c for a generic c
a=-.31-.27j; N=400; s=np.arange(N)/N
path=np.concatenate([a+s,a+1+1j*s,a+1+1j-s,a+1j-1j*s])
v=f(path,150)
for c in (0,2.3-1.1j):
    u=v-c; wn=np.angle(np.roll(u,-1)/u).sum()/(2*np.pi); print("zeros-poles of f-c, c=",c,":",round(wn,6)); assert abs(wn)<1e-3
th=np.exp(2j*np.pi*s)
u=f(.2*th,150); print("winding round pole 0:",round(np.angle(np.roll(u,-1)/u).sum()/(2*np.pi),6))
h=(1+1j)/2; u=f(h+.2*th,150); wn=np.angle(np.roll(u,-1)/u).sum()/(2*np.pi); print("winding round (1+i)/2:",round(wn,6)); assert abs(wn-2)<1e-3
