"""LP over all (randomised) tests on a grid of cells versus the claimed best power.
Variables y_i = 1e3*P0(cell i)*phi_i, so the size constraint has unit coefficients (well scaled)."""
import numpy as np
from scipy.stats import laplace
from scipy.optimize import linprog,brentq
def cut(al): return -np.log(2*al) if al<=.5 else np.log(2*(1-al))   # c-theta0
def power(al,d):
    c=cut(al); return .5*np.exp(-(c-d)) if c>=d else 1-.5*np.exp(c-d)
worst=viol=0
for al in (.02,.05,.3,.5,.8):
    assert abs(laplace.sf(cut(al))-al)<1e-12
    for d in (.3,1,3,5):
        e=np.unique(np.r_[-30,np.linspace(-12,18,601),0,d,cut(al),40])
        def mass(m): return np.array([laplace.cdf(b-m)-laplace.cdf(a-m) if b<=m else laplace.sf(a-m)-laplace.sf(b-m) if a>=m else laplace.cdf(b-m)-laplace.cdf(a-m) for a,b in zip(e[:-1],e[1:])])
        p0,p1=mass(0),mass(d); K=1e3
        r=linprog(-p1/p0,A_ub=[np.ones(p0.size)],b_ub=[K*al],bounds=np.c_[0*p0,K*p0])
        lp=-r.fun/K; viol=max(viol,r.x.sum()/K-al); worst=max(worst,abs(lp-power(al,d)))
        assert abs(lp-power(al,d))<1e-8,(al,d,lp,power(al,d))
        assert abs(laplace.sf(cut(al)-d)-power(al,d))<1e-12
print("largest |LP optimum - claimed power|",worst,"size violation",viol)
d=brentq(lambda d:laplace.sf(np.log(10)-d)-.95,0,20); print("threshold",d,2*np.log(10)); assert abs(d-2*np.log(10))<1e-9
print("PASS")
