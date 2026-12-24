# Full nonlinear potential flow (collocation) against the linearised result.
import numpy as np, sympy as sp
x,Y,U,h,k=sp.symbols('x y U h k',positive=True)
ph=U*h*sp.sin(k*x)*sp.exp(-k*Y)
assert sp.simplify(sp.diff(ph,x,2)+sp.diff(ph,Y,2))==0
assert sp.simplify(sp.diff(ph,Y).subs(Y,0)-U*sp.diff(h*sp.cos(k*x),x))==0
def dp(hk,Fr,N=16):           # k=1,U=1,rho=1,g=1/Fr, Fr=kU^2/g
    X=np.linspace(0,np.pi,60); eta=hk*np.cos(X); ex=-hk*np.sin(X); n=np.arange(1,N+1)
    e=np.exp(-np.outer(eta,n)); C=np.cos(np.outer(X,n)); S=np.sin(np.outer(X,n))
    # phi=sum a_n sin(nx)e^{-ny}; -eta_x(1+phi_x)+phi_y=0
    M=-ex[:,None]*(n*C*e)-n*S*e
    a,*_=np.linalg.lstsq(M,ex,rcond=None); assert np.abs(M@a-ex).max()<1e-9
    q2=(1+(n*C*e)@a)**2+((n*S*e)@a)**2
    p=-0.5*q2-eta/Fr
    return p[0]-p[-1]
for Fr in (0.01,1,100):
    for hk in (0.1,0.05,0.025):
        lin=-2*hk*(1+1/Fr); print(Fr,hk,dp(hk,Fr),lin,"rel err",dp(hk,Fr)/lin-1)
        assert abs(dp(hk,Fr)/lin-1)<5*hk**2
print("ok (relative error O((hk)^2))")
