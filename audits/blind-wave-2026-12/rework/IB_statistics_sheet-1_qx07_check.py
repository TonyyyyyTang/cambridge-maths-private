import numpy as np
from scipy.stats import poisson
x=[3,1,4,6,2]; lam=np.array([1,1.5]); pr=np.array([.4,.6])
L=np.array([poisson.pmf(x,l).prod() for l in lam]); post=L*pr/(L*pr).sum()
print("likelihoods",L,"posterior",post,"ratio",L[1]/L[0],1.5**16*np.exp(-2.5)); assert list(post.round(3))==[.012,.988]
# sequential updating agrees
q=pr.copy()
for a in x: q=q*poisson.pmf(a,lam); q/=q.sum()
assert np.allclose(q,post)
# Direct simulation of the joint model, conditioning on the sum 16 (sufficient)
rng=np.random.default_rng(0); l=np.where(rng.random(2*10**7)<.4,1,1.5); s=rng.poisson(5*l); h=l[s==16]
f=(h==1).mean(); print("simulation P(lambda=1|sum=16)=%.4f +- %.4f"%(f,np.sqrt(f*(1-f)/len(h)))); assert abs(f-post[0])<4*np.sqrt(f*(1-f)/len(h))
