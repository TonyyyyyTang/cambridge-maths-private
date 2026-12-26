"""Discretise [0,1] and use linear programming over ALL (also randomised) three-way tests."""
import numpy as np
from scipy.optimize import linprog
N=1000; e=np.linspace(0,1,N+1); p0=np.diff(e); p1=np.diff(e**2)
i0=e[1:]<=.5+1e-12; i1=e[:-1]>=.6-1e-12; st=~i0&~i1
a0=p0[i1].sum(); a1=p1[i0].sum(); g0=p0[st].sum(); g1=p1[st].sum()
print("alpha*,gamma*",a0,a1,g0,g1); assert np.allclose([a0,a1,g0,g1],[.4,.25,.1,.11])
# part 1: best two-way test of size .1
r=linprog(p1,A_ub=[-p0],b_ub=[-.9],bounds=(0,1)) # vars = prob accept H0
print("min alpha1 at size .1:",r.fun); assert abs(r.fun-.81)<1e-6
# cost optimality pointwise
for pi0 in (.01,.2,.5,.8,.99):
    pi1=1-pi0; w0=1+1.2*pi1/pi0; w1=1/pi1
    C=np.array([pi1*w1*p1,pi0*w0*p0,pi0*p0+pi1*p1]); best=C.min(0).sum()
    cs=pi0*(w0*a0+g0)+pi1*(w1*a1+g1); print(pi0,best,cs); assert abs(best-cs)<1e-12
# final claim: minimise gamma_i subject to alpha constraints; vars (acc0, acc1), star = 1-acc0-acc1
for p,g in ((p0,g0),(p1,g1)):
    A=np.vstack([np.r_[p1,0*p1],np.r_[0*p0,p0]]); from scipy.sparse import csr_matrix,hstack,identity,vstack
    AA=vstack([csr_matrix(A),hstack([identity(N),identity(N)])]); b=np.r_[a1,a0,np.ones(N)]
    r=linprog(-np.r_[p,p],A_ub=AA,b_ub=b,bounds=(0,1)); m=1+r.fun
    print("min gamma",m,"claim",g); assert abs(m-g)<1e-6
print("PASS")
