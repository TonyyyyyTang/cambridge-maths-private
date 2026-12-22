import sympy as sp, numpy as np
x=np.linspace(-60,60,240001)
# i) value at 1/n stays tanh 1 from the limit value 1
for n in (1,10,1000): assert abs(1-np.tanh(n*(1/n)))>0.23
# ii) sup |f_n - sin| = 2 sin(1/(2n)) <= 1/n
for n in (1,5,50,500):
    s=abs(np.sin(x+1/n)-np.sin(x)).max()
    assert s<=1/n and abs(s-2*np.sin(1/(2*n)))<1e-5
# iii) g = e^x/cosh(ax) bounded iff |a|>=1
X=sp.symbols('x',real=True)
E=lambda a: 2/(sp.exp((a-1)*X)+sp.exp((-a-1)*X))
assert sp.limit(E(1),X,sp.oo)==2 and sp.limit(E(1),X,-sp.oo)==0
R=sp.Rational
for a in (R(1,2),R(9,10),0): assert sp.limit(sp.expand(1/E(a)),X,sp.oo)==0
g=lambda a,x: 2/(np.exp((a-1)*x)+np.exp((-a-1)*x))
for a in (1,-1,1.0001,1.5,-3): assert g(a,x).max()<=2+1e-12
for a in (0,.5,-.5,.9): 
    y=np.linspace(0,60,1000); assert np.all(g(a,y)>=np.exp((1-abs(a))*y)*(1-1e-12))
for a in (1,2):
    for n in (1,10,100):
        fn=np.exp(1/n)*g(a,x)
        assert abs(fn-g(a,x)).max()<=2*(np.exp(1/n)-1)+1e-12
# iv) limit 4h' : h=sin, h=x^2 (h' unbounded, uniformly cts), h=log cosh
hs=[(np.sin,np.cos),(lambda x:x**2,lambda x:2*x),(lambda x:np.logaddexp(x,-x),np.tanh)]
y=np.linspace(-20,20,40001)
for h,dh in hs:
    for n in (2,10,100):
        fn=2*n*(h(y+1/n)-h(y-1/n))
        assert abs(fn-4*dh(y)).max()<=4*2/n+1e-8            # h' is 2-Lipschitz in each case
        assert abs(fn-dh(y)).max()>1                        # constant 4 matters
print("PASS: i) no, ii) yes, iii) iff |a|>=1, iv) yes with limit 4h'")
