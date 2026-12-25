"""Bernoulli(theta)^3: T=(x1+x2,x3) is sufficient, not minimal. Merge the points as in the question and
test sufficiency from the definition (conditional law given T1 free of theta). Also the zero-likelihood caveat."""
import sympy as sp
from itertools import product
t=sp.symbols('t',positive=True)
Om=list(product((0,1),repeat=3)); f={z:t**sum(z)*(1-t)**(3-sum(z)) for z in Om}
def suff(f,T):
    for v in {T(z) for z in f}:
        c=[z for z in f if T(z)==v]; tot=sum(f[z] for z in c)
        if sp.simplify(tot)==0: continue
        if any(sp.simplify(sp.diff(sp.simplify(f[z]/tot),t))!=0 for z in c): return False
    return True
T=lambda z:(z[0]+z[1],z[2]); assert suff(f,T)
n=0
for x in Om:
    for y in Om:
        if T(x)!=T(y):
            T1=lambda z:T(x) if z==y else T(z)
            free=sp.simplify(sp.diff(sp.simplify(f[x]/f[y]),t))==0
            assert suff(f,T1)==free; n+=free
            if free: assert T1(x)==T1(y)   # T not a function of T1
print("pairs satisfying the hypothesis:",n)
# caveat: ratio identically 0 (x impossible): conclusion can fail
g={'x':sp.Integer(0),'z':t,'y':1-t}; T0={'x':0,'z':0,'y':1}
assert suff(g,lambda z:T0[z]) and not suff(g,lambda z:0 if z=='y' else T0[z])
print("ratio identically zero: T sufficient, T1 not -> positivity needed"); print("ok")
