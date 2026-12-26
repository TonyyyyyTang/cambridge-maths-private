"""E[X1/2|T] = (min+max)/4 tested by exact moments; unbiasedness and mean square errors."""
import sympy as sp, numpy as np
th=sp.symbols('theta',positive=True); a,b,x=sp.symbols('a b x')
# Defining property of the conditional expectation, exact, n=3, by splitting the cube into orderings
x1,x2,x3=sp.symbols('x1:4'); import itertools
def E(fn):          # expectation for theta=1, density 1/8 on (1,3)^3; fn(x1,min,max)
    tot=0
    for p in itertools.permutations((x1,x2,x3)):
        u,v,w=p; g=sp.expand(fn(x1,u,w))
        tot+=sp.integrate(sp.integrate(sp.integrate(g,(u,1,v)),(v,1,w)),(w,1,3))
    return tot/8
for i in range(3):
    for j in range(3):
        assert E(lambda q,u,w:q/2*u**i*w**j)==E(lambda q,u,w:(u+w)/4*u**i*w**j)
print("E[(X1/2) h(T)] = E[(min+max)/4 h(T)] exactly for h=min^i max^j, n=3")
for n in range(2,7):
    d=n*(n-1)*(b-a)**(n-2)/(2*th)**n
    I=lambda g:sp.simplify(sp.integrate(sp.integrate(sp.expand(g*d),(a,th,b)),(b,th,3*th)))
    m=I((a+b)/4); v=sp.simplify(I(((a+b)/4)**2)-m**2)
    assert I(sp.Integer(1))==1 and m==th and sp.simplify(v-th**2/(2*(n+1)*(n+2)))==0
    print("n",n,"mean",m,"mse",v)
assert sp.integrate(x/2/(2*th),(x,th,3*th))==th
assert sp.simplify(sp.integrate((x/2-th)**2/(2*th),(x,th,3*th))-th**2/12)==0
rng=np.random.default_rng(1); s=rng.uniform(1.7,5.1,(400000,5)); e=(s.min(1)+s.max(1))/4
print("MC n=5 theta=1.7: mean",e.mean(),"mse",((e-1.7)**2).mean(),"theory",1.7**2/84)
assert abs(e.mean()-1.7)<2e-3
print("ALL OK")
