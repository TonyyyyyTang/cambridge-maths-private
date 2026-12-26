import sympy as sp, numpy as np
w,t,n,e,m,e0,c=sp.symbols('omega tau n e m epsilon0 c',positive=True); z,T,E0=sp.symbols('z t E0')
k=sp.symbols('k')
sig=n*e**2*t/m/(1-sp.I*w*t)
# drift ODE
v0=e*t/m*E0/(1-sp.I*w*t); ph=sp.exp(-sp.I*w*T)
assert sp.simplify(sp.diff(v0*ph,T)+v0*ph/t-e/m*E0*ph)==0
assert sp.simplify(n*e*v0-sig*E0)==0
# Maxwell: E along x, k along z; B from Faraday; Ampere-Maxwell gives k^2
Ex=E0*sp.exp(sp.I*(k*z-w*T)); By=k/w*Ex
assert sp.simplify(sp.diff(Ex,z)+sp.diff(By,T))==0
amp=-sp.diff(By,z)-(sig*Ex/(e0*c**2)+sp.diff(Ex,T)/c**2)
k2=sp.solve(sp.simplify(amp/Ex),k**2)[0]
er=1+sp.I*sig/(w*e0)
assert sp.simplify(k2-w**2/c**2*er)==0
wp2=n*e**2/(m*e0)
assert sp.simplify(sp.limit(er,t,sp.oo)-(1-wp2/w**2))==0
# exact roots versus approximation (units c=wp=1)
for W in (.2,.6,.9):
    for tau in (1e2,1e4):
        kk=np.sqrt(W**2*(1+1j*tau/(1-1j*W*tau)/W)+0j)
        kk=kk if kk.imag>0 else -kk
        print(W,tau,kk,"kappa",np.sqrt(1-W**2)); assert abs(kk-1j*np.sqrt(1-W**2))<3/(W*tau)
# Monte Carlo of the collision model (e/m*E=1,tau=1): mean velocity 1-exp(-t)
rng=np.random.default_rng(1); M=200000; v=np.zeros(M); dt=.005
for i in range(400):
    v+=dt; hit=rng.random(M)<dt; v[hit]=rng.normal(size=hit.sum())
print("MC",v.mean(),1-np.exp(-2)); assert abs(v.mean()-1+np.exp(-2))<.01
print("PASS")
