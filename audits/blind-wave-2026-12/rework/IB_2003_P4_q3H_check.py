from fractions import Fraction as F
from math import comb
import numpy as np
from scipy.stats import chi2
O=[3,21,85,110,62,32,7]; E=[F(320*comb(6,k),64) for k in range(7)]
assert E==[5,30,75,100,75,30,5] and sum(O)==320==sum(E)
X=sum((o-e)**2/e for o,e in zip(O,E)); print('X2 =',X,float(X))
print('95% points',[round(chi2.ppf(.95,d),2) for d in (5,6,7)],'p-value (6 df)',chi2.sf(float(X),6))
print('LR statistic',2*sum(o*np.log(o/float(e)) for o,e in zip(O,E)))
r=np.random.default_rng(1).multinomial(320,[comb(6,k)/64 for k in range(7)],size=400000)
e=np.array([float(q) for q in E]); T=((r-e)**2/e).sum(1)
print('simulated P(X2>=9.02|H0)',(T>=float(X)-1e-9).mean(),' simulated size at 12.59',(T>12.59).mean())
