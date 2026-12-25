import numpy as np
from scipy.stats import chi2,chi2_contingency
O=np.array([[103,145,252],[140,136,224]]); E=O.sum(1)[:,None]*O.sum(0)/O.sum()
X=((O-E)**2/E); print('E',E[0],'contributions',X[0],'X2',X.sum()); G=2*(O*np.log(O/E)).sum()
print('LR statistic',G,'p',chi2.sf(X.sum(),2),chi2.sf(G,2)); print(chi2_contingency(O)[:3])
print('critical',chi2.ppf([.95,.99],2))
rng=np.random.default_rng(3); p=O.sum(0)/1000; N=400000
A=rng.multinomial(500,p,N);B=rng.multinomial(500,p,N)
T=((A-B)**2/(A+B)).sum(1); print('simulated null: P(T>5.99)',(T>5.99).mean(),'P(T>9.21)',(T>9.21).mean(),'P(T>=obs)',(T>=X.sum()-1e-9).mean())
