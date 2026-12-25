import sympy as sp, numpy as np
r,t,a,s,e,R=sp.symbols('r t a sigma epsilon0 rho0',positive=True)
rho=R*sp.exp(-s*t/e); Ei=rho*r/(2*e); Eo=R*a**2/(2*e*r); Sg=R*a/2*(1-sp.exp(-s*t/e))
Z=lambda q: sp.simplify(q)==0
assert Z(sp.diff(rho,t)+s*rho/e) and Z(sp.diff(r*Ei,r)/r-rho/e) and Z(sp.diff(r*Eo,r))
assert Z(s*Ei+e*sp.diff(Ei,t)) and Z(sp.diff(Eo,t))          # Ampere-Maxwell with B=0
assert Z((Eo-Ei).subs(r,a)-Sg/e) and Z(sp.diff(Sg,t)-(s*Ei).subs(r,a)) and Sg.subs(t,0)==0
assert Z(sp.pi*a**2*rho+2*sp.pi*a*Sg-sp.pi*a**2*R)
print("symbolic: Gauss, Ampere-Maxwell, surface jump, charge conservation ok")
# independent finite-volume simulation: only Gauss + charge conservation (units a=sigma=eps0=rho0=1)
N=100; f=np.linspace(0,1,N+1); q=np.pi*(f[1:]**2-f[:-1]**2); qs=0.; dt=1e-4
for _ in range(10000):
    enc=np.concatenate([[0],np.cumsum(q)]); I=enc.copy()     # j=E, I=2 pi r E=enclosed charge
    q-=dt*(I[1:]-I[:-1]); qs+=dt*I[-1]
dens=q/(np.pi*(f[1:]**2-f[:-1]**2))
print("t=1 density",dens.min(),dens.max(),"expected",np.exp(-1),"; surface",qs/(2*np.pi),"expected",(1-np.exp(-1))/2)
assert np.allclose(dens,np.exp(-1),atol=1e-4) and abs(qs/(2*np.pi)-(1-np.exp(-1))/2)<1e-4
