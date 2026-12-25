"""Numerical test of the fixed-point bound d(theta f,theta g) <= rho(f,g)/(1-lambda_f) on X=[0,1]."""
import numpy as np
rng=np.random.default_rng(0); X=np.linspace(0,1,20001); worst=0
def rnd():
    lam=rng.uniform(0,.97); w=rng.uniform(.5,6); p=rng.uniform(0,6); c=rng.uniform(0,1)
    # clipping to [0,1] is 1-Lipschitz, so this is a lam-contraction of [0,1]
    return lam,lambda x:np.clip(c+lam*np.sin(w*x+p)/w,0,1)
def fix(f):
    x=.5
    for _ in range(3000): x=float(f(x))
    return x
for _ in range(400):
    (l,f),(m,g)=rnd(),rnd()
    a,b=fix(f),fix(g); assert abs(f(a)-a)<1e-12 and abs(g(b)-b)<1e-12
    rho=np.max(np.abs(f(X)-g(X)))+1e-4   # grid error allowance (Lipschitz 2, step 5e-5)
    worst=max(worst,abs(a-b)*(1-l)/rho)
    assert abs(a-b)<=rho/(1-l)
print("bound holds on 400 random pairs; max ratio",worst)
for l in (.5,.9,.99):  # equality case f=lx, g=lx+c
    c=(1-l)/2; assert abs(fix(lambda x:l*x+c)-c/(1-l))<1e-9
print("equality for f=lx, g=lx+c: constant 1/(1-lambda) is sharp\nALL PASS")
