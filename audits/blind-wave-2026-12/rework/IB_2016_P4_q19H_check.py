import numpy as np
from scipy import stats
x=np.array([-3.,-1,.5,1.5,2]); n=5; one=np.ones(n); Sxx=x@x
ca=one/n; cb=x/Sxx; R=np.eye(n)-np.outer(one,ca)-np.outer(x,cb)
assert max(abs(ca@cb),abs(R@ca).max(),abs(R@cb).max())<1e-14
assert np.allclose(R@R,R) and np.isclose(np.trace(R),n-2); print("covariances vanish; residual projection rank",np.trace(R))
rng=np.random.default_rng(0); M=400000; c=stats.t.ppf(.975,n-2)
def T(al,be,sg):
  Y=al+be*x+sg*rng.standard_normal((M,n)); ah=Y@ca; bh=Y@cb; rss=((Y@R)**2).sum(1)
  # direct GLR: RSS0/RSS with RSS0 obtained by least squares through origin
  rss0=((Y-np.outer(Y@x/Sxx,x))**2).sum(1)
  t=np.sqrt(n)*ah/np.sqrt(rss/(n-2)); assert np.allclose(rss0/rss,1+t*t/(n-2)); 
  return (abs(t)>c).mean(), np.corrcoef([ah,bh,rss])
p,C=T(0,2,1.3); print("size",p,"corr\n",C.round(4)); assert abs(p-.05)<.002
for al,be,sg in ((.8,0,1),(1.6,-4,2),(-.4,7,.5)):
  print((al,be,sg),"power",T(al,be,sg)[0],"noncentral t:",stats.nct.sf(c,n-2,np.sqrt(n)*.8)+stats.nct.cdf(-c,n-2,np.sqrt(n)*.8))
