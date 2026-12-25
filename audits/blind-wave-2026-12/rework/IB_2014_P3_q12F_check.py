import numpy as np
# counterexample x^n on (0,1): pointwise ->0, sup ->1
for n in (10,100,1000): print(n, .9**n, (1-1e-9)**n)
assert .9**1000<1e-40 and (1-1e-9)**1000>.99
# g_n on [alpha,beta] inside (0,1), f' unbounded and non-differentiable inside
f=lambda x:np.log(x)+np.abs(x-.5)**1.5; d=lambda x:1/x+1.5*np.sign(x-.5)*np.abs(x-.5)**.5
X=np.linspace(.1,.9,20001); s=[]
for n in (20,100,1000,10000,100000): s.append(np.abs(n*(f(X+1/n)-f(X))-d(X)).max())
print("sup on [.1,.9]:",s); assert all(u>v for u,v in zip(s,s[1:])) and s[-1]<.01
# not uniform on all of (0,1) even where defined: x=1/n gives n(log2) vs n
n=1e4; x=1/n; print("at x=1/n error",abs(n*(np.log(x+1/n)-np.log(x))-1/x)); print("ok")
