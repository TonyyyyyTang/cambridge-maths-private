import numpy as np, sympy as sp
x,a,p=sp.symbols('x a p',positive=True)
assert sp.simplify(sp.diff(x**a/a,x,2)-(a-1)*x**(a-2))==0
X=np.r_[0,np.logspace(-9,4,400001)]          # grid for sup over x>0 (0 excluded below)
P=np.r_[-np.logspace(3,-9,20001),0,np.logspace(-9,4,400001)]
for A in (1.3,2.,3.7):
    b=A/(A-1); fs=lambda q:np.where(q>0,np.abs(q)**b/b,0.)
    for q in (.2,1.,2.3): assert abs((q*X[1:]-X[1:]**A/A).max()-fs(q))<1e-6*max(1,fs(q)),(A,q)
    for q in (0.,-.5,-4.): 
        m=(q*X[1:]-X[1:]**A/A).max(); assert -1e-7<m<0
    for y in (.3,1.,2.): 
        assert abs((y*P-fs(P)).max()-y**A/A)<1e-6*max(1,y**A/A),(A,y)
    assert (0*P-fs(P)).max()==0
    print('a=',A,'f*(p)=p^b/b (p>0), 0 (p<=0); f**=x^a/a (x>0), 0 at x=0; f**(-1) on |p|<=1000:',(-P-fs(P)).max())
r=np.random.default_rng(0); x_,y_=np.exp(r.normal(0,1,(2,10**6))); R=1+np.exp(r.normal(0,1,10**6)); S=R/(R-1)
with np.errstate(over='ignore'): D=x_**R/R+y_**S/S-x_*y_
print('min Young gap over 10^6 random points',np.nanmin(D))
y_=x_**(R-1); D=(x_**R/R+y_**S/S-x_*y_)/(x_*y_); print('max relative gap at y=x^(r-1)',np.nanmax(abs(D)))
