import numpy as np, sympy as sp
for p in (0.6,0.75,0.9):
    q=1-p; rho=q/p; L=400; N=2*L+1; idx=lambda i:i+L
    # r_i(n) by direct evolution of the law (box never left from |i|<=6 for n<=390)
    n=390
    for i in range(-6,7):
        mu=np.zeros(N); mu[idx(i)]=1; tot=0; 
        for t in range(n):
            tot+=mu[idx(0)]
            nu=np.zeros(N); nu[1:]+=p*mu[:-1]; nu[:-1]+=q*mu[1:]; mu=nu
        r=(1 if i<=0 else rho**i)/(p-q)
        assert tot<=r+1e-9 and r-tot<(2e-2 if p==.6 else 1e-8),(p,i,tot,r)
    # h_i by first-passage evolution (0 absorbing)
    for i in (-5,-1,1,2,5):
        mu=np.zeros(N); mu[idx(i)]=1; hit=0
        for t in range(n):
            nu=np.zeros(N); nu[1:]+=p*mu[:-1]; nu[:-1]+=q*mu[1:]; hit+=nu[idx(0)]; nu[idx(0)]=0; mu=nu
        assert abs(hit-(1 if i<0 else rho**i))<1e-3,(p,i,hit)
    # law of V0(T1) from X0=1: evolve (position,count), killing at 1
    K=60; M=np.zeros((N,K)); M[idx(1),0]=1; dist=np.zeros(K)
    for t in range(n):
        Q=np.zeros_like(M); Q[1:]+=p*M[:-1]; Q[:-1]+=q*M[1:]
        z=Q[idx(0)].copy(); Q[idx(0),1:]=z[:-1]; Q[idx(0),0]=0
        dist+=Q[idx(1)]; Q[idx(1)]=0; M=Q
    dist+=M.sum(0)       # paths not yet back at 1 (T1=infinity, up to tiny error)
    tail=dist[::-1].cumsum()[::-1]
    for k in range(8): assert abs(tail[k]-q**k)<1e-3,(p,k,tail[k])
    assert abs((np.arange(K)*dist).sum()-q/p)<1e-3
print("r_i(n), h_i, law and mean of V0(T1): simulated evolution agrees")
# printed system versus correct system
p=sp.symbols('p',positive=True); q=1-p; rho=q/p
A,B,C,D=sp.symbols('A B C D')
x1=A+B*rho; xm=C+D/rho
r1=rho/(p-q); r0=rm=1/(p-q)
print("true r in corrected eqn, residual:",sp.simplify(r0-1-p*r1-q*rm))
print("true r in printed eqn, residual:",sp.factor(sp.simplify(r0-1-q*r1-p*rm)))
sol=sp.solve([A+B-C-D, A+B-1-q*x1-p*xm],[B,C],dict=True)[0]
claim=p/(q*(p-q))+D*(p/q)**2
print("printed system: B - claimed =",sp.simplify(sol[B]-claim))
import random
for _ in range(2000):
    P=random.uniform(.51,.99);a=random.uniform(0,3);d=random.uniform(0,3)
    b=float(claim.subs({p:P,D:d}));c=a+b-d;R=(1-P)/P
    for i in range(-8,9):
        x=a+b*R**i if i>=0 else c+d*R**i
        assert x>=(1 if i<=0 else R**i)/(2*P-1)-1e-9
print("x_i>=r_i for 2000 random nonnegative solutions of the printed system")
