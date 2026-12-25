import numpy as np
from fractions import Fraction as F
from math import comb,exp
from scipy import stats, optimize
O=[116,94,40,6]; N=sum(O); th=F(sum(k*o for k,o in enumerate(O)),3*N)
E=[N*comb(3,k)*th**k*(1-th)**(3-k) for k in range(4)]
X2=sum((o-e)**2/e for o,e in zip(O,E)); print("N",N,"theta",th,"E",[str(e) for e in E],"X2",X2,float(X2),"p",exp(-float(X2)/2))
nl=lambda q:-sum(o*np.log(comb(3,k)*q**k*(1-q)**(3-k)) for k,o in enumerate(O))
assert abs(optimize.minimize_scalar(nl,bounds=(.01,.99),method='bounded').x-.25)<1e-4
G=2*sum(o*np.log(o/float(e)) for o,e in zip(O,E)); print("LR statistic",G)
# parametric bootstrap with theta re-estimated: null law close to chi^2_2
rng=np.random.default_rng(0); S=rng.multinomial(N,[float(e)/N for e in E],size=400000)
t=(S@np.arange(4))/(3*N); Eb=np.stack([N*comb(3,k)*t**k*(1-t)**(3-k) for k in range(4)],1); s=((S-Eb)**2/Eb).sum(1)
print("bootstrap p",(s>=float(X2)-1e-12).mean(),"P(X2>5.99)",(s>5.99).mean(),"mean",s.mean())
# pooling {2,3}: theta re-estimated from grouped data
Pg=lambda q:np.array([(1-q)**3,3*q*(1-q)**2,3*q*q-2*q**3]); Og=np.array([116,94,46])
q=optimize.minimize_scalar(lambda q:-(Og*np.log(Pg(q))).sum(),bounds=(.01,.99),method='bounded').x
print("pooled: theta",q,"X2",((Og-N*Pg(q))**2/(N*Pg(q))).sum(),"with theta=1/4:",((Og-N*Pg(.25))**2/(N*Pg(.25))).sum())
assert X2==F(104,27); print("OK")
