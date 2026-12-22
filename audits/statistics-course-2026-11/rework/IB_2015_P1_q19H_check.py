import sympy as sp, itertools
from sympy import binomial as C, Rational as Q
th=sp.symbols('theta')
def pm(m,x): return C(m,x)*th**x*(1-th)**(m-x)
for m,n in [(1,1),(1,3),(2,2),(3,2),(2,3),(3,3),(1,4)]:
    pts=[]
    for xs in itertools.product(range(m+1),repeat=n):
        p=sp.Integer(1)
        for x in xs: p*=pm(m,x)
        pts.append((xs,p))
    PT={t:sp.expand(sum(p for xs,p in pts if sum(xs)==t)) for t in range(m*n+1)}
    for t in PT: assert sp.expand(PT[t]-C(m*n,t)*th**t*(1-th)**(m*n-t))==0
    for xs,p in pts:   # sufficiency: conditional pmf free of theta
        w=sp.Integer(1)
        for x in xs: w*=C(m,x)
        assert sp.expand(p-PT[sum(xs)]*w/C(m*n,sum(xs)))==0
    for t in PT:       # E(X1/m | T=t)=t/(mn)
        num=sp.expand(sum(Q(xs[0],m)*p for xs,p in pts if sum(xs)==t))
        assert sp.expand(num-Q(t,m*n)*PT[t])==0
        if n>1:
            h=[C(m,x)*C(m*(n-1),t-x) for x in range(min(m,t)+1)]
            assert sum(h)==C(m*n,t) and sum(x*w for x,w in enumerate(h))/sp.Integer(sum(h))==Q(t,n)
    def E(f): return sp.expand(sum(f(xs)*p for xs,p in pts))
    assert sp.expand(E(lambda x:Q(x[0],m))-th)==0
    assert sp.expand(E(lambda x:Q(sum(x),m*n))-th)==0
    vt=E(lambda x:(Q(x[0],m)-th)**2); vh=E(lambda x:(Q(sum(x),m*n)-th)**2)
    assert sp.expand(vt-th*(1-th)/m)==0 and sp.expand(vh-th*(1-th)/(m*n))==0
    for x1 in range(m+1):  # E(T|X1=x1)=x1+(n-1)m theta
        lhs=sp.expand(sum(sum(xs)*p for xs,p in pts if xs[0]==x1))
        assert sp.expand(lhs-(x1+(n-1)*m*th)*pm(m,x1))==0
    W=lambda x:(x[0]+(n-1)*m*th)/(m*n)
    assert sp.expand(E(W)-th)==0 and sp.expand(E(lambda x:(W(x)-th)**2)-th*(1-th)/(m*n**2))==0
print("PASS sufficiency, E(X1/m|T)=T/(mn), variances, E(T|X1)=X1+(n-1)m theta (exact enumeration)")
