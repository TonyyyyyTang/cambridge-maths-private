import numpy as np
# T(l,x)=k cos(x)+l^2 on R x R : contraction factor k. Tests continuity estimate
# d(x*(l),x*(m)) <= d(T(l,x*(m)),T(m,x*(m)))/(1-k), and uniqueness from distant starts.
k=.9
T=lambda l,x:k*np.cos(x)+l*l
def fp(l,x0):
    x=x0
    for _ in range(3000): x=T(l,x)
    return x
L=np.linspace(-2,2,41); X=np.array([fp(l,0.) for l in L]); Y=np.array([fp(l,50.) for l in L])
assert abs(X-Y).max()<1e-12 and abs(T(L,X)-X).max()<1e-12
r=0
for i in range(41):
    for j in range(41):
        rhs=abs(T(L[i],X[j])-T(L[j],X[j]))/(1-k)
        assert abs(X[i]-X[j])<=rhs+1e-11
        if rhs>1e-9: r=max(r,abs(X[i]-X[j])/rhs)
print("estimate holds on 41x41 parameter pairs; max ratio",r)
# completeness criterion: in Q (incomplete) the sets F_n=Q n [sqrt2-1/n,sqrt2+1/n] have empty intersection
from fractions import Fraction as Fr
for q in [Fr(7,5),Fr(1414213,1000000),Fr(99,70)]:
    d=abs(q*q-2); assert d>0   # each rational is excluded: q^2 != 2, so |q-sqrt2|>0>... for large n
    n=next(n for n in range(1,10**8,1000) if abs(float(q)-2**.5)>1/n); print("rational",q,"leaves F_n by n =",n)
