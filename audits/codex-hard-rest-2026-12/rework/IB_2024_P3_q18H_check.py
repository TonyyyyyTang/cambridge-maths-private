import numpy as np
from scipy.stats import norm
from scipy.integrate import quad
from scipy.optimize import brentq
def m1(x,n,t): return quad(lambda u:norm.pdf(x,u,n**-.5)*norm.pdf(u,0,t),-np.inf,np.inf,points=None)[0] if n<30 else \
    quad(lambda u:norm.pdf(x,u,n**-.5)*norm.pdf(u,0,t),x-12/n**.5,x+12/n**.5,epsabs=1e-14)[0]
def q(x,n,t): return 1/(1+np.exp(n*n*t*t*x*x/(2*(1+n*t*t)))/np.sqrt(1+n*t*t))
p=lambda x,n: 2*norm.sf(n**.5*abs(x))
for n,t in ((5,.7),(100,1),(20,2)):
    for x in (0,.1,-.35,1):
        f0=norm.pdf(x,0,n**-.5); d=m1(x,n,t)
        closed=np.sqrt(n/(2*np.pi*(1+n*t*t)))*np.exp(-n*x*x/(2*(1+n*t*t)))
        assert abs(d-closed)<1e-7 and abs(f0/(f0+d)-q(x,n,t))<1e-6
# p-value by simulation
rng=np.random.default_rng(0); s=rng.normal(0,.1,10**6)
assert abs((abs(s)>=.15).mean()-p(.15,100))<2e-3
print("p(0),q(0) =",p(0,100),q(0,100,1), "sqrt101/(1+sqrt101) =",101**.5/(1+101**.5))
r=brentq(lambda x:p(x,100)-q(x,100,1),1e-4,.1); print("crossing |xbar| =",r)
g=np.linspace(0,3,300001); s=np.sign(p(g,100)-q(g,100,1)); print("sign changes on [0,3]:",(np.diff(s)!=0).sum())
assert (np.diff(s)!=0).sum()==1
for x in (.196,.5,1,2): print("x",x,"p",p(x,100),"q",q(x,100,1)); assert q(x,100,1)>p(x,100)
print("PASS")
