import sympy as sp, numpy as np
from scipy.optimize import fsolve
r,a,U=sp.symbols('r a U',positive=True); th,ka=sp.symbols('theta kappa',real=True)
phi=U*(r+a**2/r)*sp.cos(th)+ka*th/(2*sp.pi)
ur=sp.diff(phi,r); ut=sp.diff(phi,th)/r
assert sp.simplify(sp.diff(r*ur,r)/r+sp.diff(ut,th)/r)==0 and sp.simplify(ur.subs(r,a))==0
assert sp.simplify(sp.integrate(ut*r,(th,0,2*sp.pi)))==ka
ux=ur*sp.cos(th)-ut*sp.sin(th); uy=ur*sp.sin(th)+ut*sp.cos(th)
assert sp.limit(ux,r,sp.oo)-U==0 and sp.limit(uy,r,sp.oo)==0; print('Laplace, no penetration, far field, circulation ok')
rho=sp.Symbol('rho',positive=True); I=lambda e:sp.simplify(sp.integrate(sp.expand(sp.expand_trig(e)),(th,0,2*sp.pi)))
p=-rho*(ur**2+ut**2)/2
print('surface force:',I(-p.subs(r,a)*a*sp.cos(th)),I(-p.subs(r,a)*a*sp.sin(th)))
# independent: momentum balance on any circle r
fx=I(sp.expand((-p*sp.cos(th)-rho*ux*ur)*r)); fy=I(sp.expand((-p*sp.sin(th)-rho*uy*ur)*r)); print('momentum balance on circle r:',fx,fy)
assert fx==0 and sp.simplify(fy+rho*ka*U)==0 and I(-p.subs(r,a)*a*sp.sin(th))==fy
# stagnation points by brute-force root search, a=U=1
def w(v,l):
    Z=v[0]+1j*v[1]; f=1-1/Z**2-2j*l/Z   # dw/dz for w=z+1/z-(i kappa/2pi)log z, kappa=4pi l
    return [f.real,f.imag]
rng=np.random.default_rng(1)
for l in (0,.5,-.5,1,-1,1.5,-1.5):
    S=[]
    for _ in range(300):
        s,_,ok,_=fsolve(w,rng.uniform(-4,4,2),args=(l,),full_output=1)
        if ok==1 and np.hypot(*w(s,l))<1e-9 and np.hypot(*s)>1-1e-4 and not any(np.hypot(*(s-o))<1e-3 for o in S): S.append(s)
    if abs(l)<1: ex=[(np.sqrt(1-l*l),l),(-np.sqrt(1-l*l),l)]
    else: ex=[(0,np.sign(l)*(abs(l)+np.sqrt(l*l-1)))]
    print('lambda',l,'found',[tuple(np.round(s,4)+0.) for s in S],'predicted',np.round(ex,4).tolist())
    assert len(S)==len(ex) and all(min(np.hypot(*(s-np.array(e))) for s in S)<1e-3 for e in ex)
print('ALL PASSED')
