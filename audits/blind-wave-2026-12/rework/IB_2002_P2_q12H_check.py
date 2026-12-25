import numpy as np
from scipy import stats, optimize
x=np.array([73.2,74.3,75.4,73.8,74.4,76.7,76.1,73.0,74.6,74.1]); n=len(x)
S=((x-x.mean())**2).sum(); t=np.sqrt(n)*(x.mean()-75)/np.sqrt(S/(n-1))
print("mean",x.mean(),"Sxx",S,"s2",S/9,"t",t,"p",2*stats.t.sf(abs(t),9),"scipy",stats.ttest_1samp(x,75))
nll=lambda m,ls: -stats.norm.logpdf(x,m,np.exp(ls)).sum()
o={'xatol':1e-10,'fatol':1e-12,'maxiter':4000}
a=optimize.minimize(lambda q:nll(*q),[74,0],method='Nelder-Mead',options=o); b=optimize.minimize_scalar(lambda l:nll(75,l),bounds=(-3,3),method='bounded',options={'xatol':1e-10})
print("MLE",a.x[0],np.exp(2*a.x[1]),"LR numeric",np.exp(b.fun-a.fun),"formula",(1+t*t/9)**5)
assert np.isclose(np.exp(b.fun-a.fun),(1+t*t/9)**5) and abs(t)<2.26
print("CI",x.mean()+np.array([-1,1])*2.26*np.sqrt(S/90))
