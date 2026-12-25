import numpy as np
from mpmath import mp,mpf,sin,sqrt,pi
mp.dps=40
g=lambda x:sin(x*x)
for n in(1,10,10**3,10**6,10**9):
    a,b=sqrt(2*pi*n),sqrt(2*pi*n+pi/2)
    print(n,"gap",mp.nstr(b-a,5),"|g(b)-g(a)|",mp.nstr(abs(g(b)-g(a)),10),"sup|g(x)/x| past a <=",mp.nstr(1/a,5))
    assert abs(abs(g(b)-g(a))-1)<mpf(10)**-20
# linear bound |f(x)|<=|f(0)|+1+|x|/d with modulus d for eps=1
f=lambda x:3*x+2*np.sin(5*x)+np.sqrt(np.abs(x))
X=np.linspace(-500,500,1000001)
d=.05  # test d is admissible for eps=1
k=int(round(d/(X[1]-X[0]))); assert max(np.max(np.abs(f(X[j:])-f(X[:-j]))) for j in range(1,k+1))<1
assert np.all(np.abs(f(X))<=abs(f(0.))+1+np.abs(X)/d); print("linear bound holds on test function")
