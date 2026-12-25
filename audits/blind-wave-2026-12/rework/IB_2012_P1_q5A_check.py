import sympy as sp, numpy as np
r,s=sp.symbols('r s',positive=True); R,G,mu=sp.symbols('R G mu',positive=True)
# general solution by direct double integration of the ODE, then impose BCs
C1,C2=sp.symbols('C1 C2')
u=sp.integrate((sp.integrate(-G*r/mu,r)+C1)/r,r)+C2
assert sp.simplify(mu/r*sp.diff(r*sp.diff(u,r),r)+G)==0
u=u.subs(C1,0); u=sp.expand(u.subs(C2,sp.solve(u.subs(r,R),C2)[0]))
assert sp.simplify(u-G*(R**2-r**2)/(4*mu))==0
U=sp.simplify(sp.integrate(2*sp.pi*r*u,(r,0,R))/(sp.pi*R**2)); tau=sp.simplify((mu*sp.diff(u,r)).subs(r,R))
print('u =',sp.factor(u),' U =',U,' wall mu u\' =',tau)
assert sp.simplify(tau+G*R/2)==0 and sp.simplify(U-G*R**2/(8*mu))==0
assert sp.simplify(2*sp.pi*R*(-tau)-G*sp.pi*R**2)==0
# independent finite-volume solve for three viscosities (G=3,R=2)
for m in (0.1,1.,10.):
    N=400; h=2/N; rf=np.arange(N+1)*h; A=np.zeros((N,N)); b=np.zeros(N)
    rc=(np.arange(N)+.5)*h
    for i in range(N):
        b[i]=-3*rc[i]*h
        if i>0: A[i,i-1]+=m*rf[i]/h; A[i,i]-=m*rf[i]/h
        if i<N-1: A[i,i+1]+=m*rf[i+1]/h; A[i,i]-=m*rf[i+1]/h
        else: A[i,i]-=m*rf[i+1]/(h/2)
    v=np.linalg.solve(A,b); print('mu',m,'numerical wall stress',m*(0-v[-1])/(h/2),'max err u',abs(v-3*(4-rc**2)/(4*m)).max()*m)
    assert abs(m*v[-1]/(h/2)-3)<2e-2
print('OK')
