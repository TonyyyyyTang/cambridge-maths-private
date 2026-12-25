import numpy as np
X=np.linspace(0,1,2001)
for n in (2,10,1000):
    f=(1-1/n)*X; q=abs(np.diff(f)/np.diff(X)).max()
    print(n,"Lipschitz const",round(q,6),"delta(f_n,id)",abs(f-X).max())
# tau estimate d(tau f,tau g)<=delta(f,g)/(1-lam_f) on [0,1]
rng=np.random.default_rng(2); worst=0
def rnd():
    l=rng.uniform(0,.99); w=rng.uniform(0,6.28); a=rng.uniform(0,1)
    k=rng.uniform(1,5)          # l/k * (sin(kx+w)+1)/2 *... slope <= l/2 ; plus affine
    c=lambda x: l/2*x+ l/(2*k)*(np.sin(k*x+w)+1)/1*.5 + a*(1-l)
    return l,c
def fix(c):
    p=.5
    for _ in range(5000): p=c(p)
    return p
for _ in range(300):
    (l,f),(m,g)=rnd(),rnd()
    assert 0<=f(X).min() and f(X).max()<=1+1e-12
    d=abs(f(X)-g(X)).max(); r=abs(fix(f)-fix(g))*(1-l)/(d+1e-3); worst=max(worst,r); assert r<=1
print("max of d(tau f,tau g)(1-lam)/delta:",worst)
# sharp for constants-type maps f=lam x, g=lam x+c
l,c=.9,.05; print("sharp:",c/(1-l),"=",c/(1-l),"fixed points",fix(lambda x:l*x),fix(lambda x:l*x+c))
