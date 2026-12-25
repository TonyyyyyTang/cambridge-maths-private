"""Exact enumeration of all 2^n paths, n<=12."""
from itertools import product
from math import comb
from collections import Counter
for n in range(1,13):
    paths=[]
    for s in product((1,-1),repeat=n):
        p=[0]
        for e in s: p.append(p[-1]+e)
        paths.append(tuple(p))
    for a in range(0,n+3):
        if n<=9 or a in(1,2):
            Y=Counter()
            for p in paths:
                T=next((i for i,x in enumerate(p) if x==a),None)
                Y[tuple(x if T is None or i<T else 2*a-x for i,x in enumerate(p))]+=1
            assert set(Y)==set(paths) and set(Y.values())=={1}      # Y uniform on paths
        P=lambda f:sum(map(f,paths))
        assert P(lambda p:max(p)>=a and p[-1]<=a-1)==P(lambda p:p[-1]>=a+1)
        assert P(lambda p:max(p)>=a)==P(lambda p:p[-1]>=a)+P(lambda p:p[-1]>=a+1)
        if 1<=a<=n: assert P(lambda p:max(p)==a)==comb(n,(n+a+1)//2)
print('Y law, both identities (a>=0) and P(M_n=a)=C(n,floor((n+a+1)/2))/2^n verified for n<=12')
