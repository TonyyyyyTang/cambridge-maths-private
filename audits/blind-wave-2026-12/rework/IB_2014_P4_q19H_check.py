import numpy as np
from scipy import stats
rng=np.random.default_rng(3)
u=np.array([-2,-1,0,3.]);w=np.array([1,1,-3,1.]);m=4
o=np.ones(m);z=np.zeros(m)
X=np.block([[o[:,None],u[:,None],z[:,None],z[:,None]],[z[:,None],z[:,None],o[:,None],w[:,None]]])
beta=np.array([1,.5,-2,1.5]);s=1.7;Su,Sw=u@u,w@w
assert np.allclose(X.T@X,np.diag([m,Su,m,Sw])) and np.linalg.matrix_rank(X)==4
N=400000;Y=X@beta+rng.normal(0,s,(N,2*m));V,Z=Y[:,:m],Y[:,m:]
B=np.c_[V.mean(1),V@u/Su,Z.mean(1),Z@w/Sw]
assert np.allclose(B[:5],[np.linalg.lstsq(X,y,rcond=None)[0] for y in Y[:5]])
assert np.allclose(np.cov(B.T),s*s*np.linalg.inv(X.T@X),atol=.02)
RSS=((Y-B@X.T)**2).sum(1)
assert np.allclose(RSS,((V-B[:,[0]]-B[:,[1]]*u)**2).sum(1)+((Z-B[:,[2]]-B[:,[3]]*w)**2).sum(1))
print("E RSS/(2m-4)",RSS.mean()/(2*m-4),"target",s*s);assert abs(RSS.mean()/(2*m-4)-s*s)<.02
D=B[:,1]-B[:,3];k=1/Su+1/Sw
assert stats.kstest(D,stats.norm(beta[1]-beta[3],s*k**.5).cdf).statistic<.004
h=stats.t.ppf(.975,2*m-4)*np.sqrt(RSS/(2*m-4)*k)
c=np.mean(abs(D-(beta[1]-beta[3]))<h);print("coverage",c);assert abs(c-.95)<.002
print("ALL PASS")
