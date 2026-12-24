import numpy as np
from scipy.optimize import brentq, minimize_scalar
rng=np.random.default_rng(1)
# relation from raw Bernoulli + mass conservation + wall law
for _ in range(200):
    r0,b,rho,V,v,p0=rng.uniform(.2,2,6); u=v*V
    p=p0+rho*(V*V-u*u)/2; r=r0+b*(p-p0); inner=r0*np.sqrt(V/u); h=r-inner
    k=2*b*rho*V*V/r0
    assert abs(h/r0-(1-v**-.5+k*(1-v*v)/4))<1e-10
H=lambda v,k:1-v**-.5+k*(1-v*v)/4
for k in (.05,.3,.9,1,1.2,3,10,80):
    o=minimize_scalar(lambda v:-H(v,k),bounds=(1e-3,20),method='bounded',options={'xatol':1e-12})
    assert abs(o.x-k**-.4)<1e-5 and abs(-o.fun-(1+k/4-1.25*k**.2))<1e-10
    w=brentq(lambda w:w+w*w+w**3+w**4-4/k,1e-9,50)
    assert abs(H(w*w,k))<1e-9
    assert (w*w<1)==(k>1) or k==1
    print(f"k={k}: v_c={o.x:.4f}, H_c={-o.fun:.5f}, second zero v_1={w*w:.4f}")
# follow both continuous branches through H(z)=Hc*exp(-z^2), k=3
k=3.;vc=k**-.4;Hc=1+k/4-1.25*k**.2
v1=brentq(lambda v:H(v,k),1e-3,vc)
hi=brentq(lambda v:H(v,k)-Hc*np.exp(-36),vc,5); lo=brentq(lambda v:H(v,k)-Hc*np.exp(-36),1e-3,vc)
assert abs(hi-1)<1e-9 and abs(lo-v1)<1e-9 and v1<1
print("entry v=1, exit v=%.4f when H_m=H_c, k=3"%lo)
