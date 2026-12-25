import numpy as np
from scipy.integrate import quad
f=lambda x:(1+x)*np.exp(-x)          # f(0)!=0, not odd
g=lambda x:np.exp(-2*x)*(1+np.cos(x))
Q=lambda F,pts=None:quad(F,0,40,points=pts,limit=400,epsabs=1e-10)[0]
h=lambda x:.5*Q(lambda u:f(u)*(g(abs(x-u))-g(x+u)),[x])
h2=lambda x:.5*Q(lambda u:g(u)*(f(x+u)+np.sign(x-u)*f(abs(x-u))),[x])
j=lambda x:.5*Q(lambda u:f(u)*(g(abs(x-u))+g(x+u)),[x])
xs,ws=np.polynomial.legendre.leggauss(160); xs=20*(xs+1); ws=20*ws
H=np.array([h(x) for x in xs]);J=np.array([j(x) for x in xs])
for x in (.3,1.,2.7): assert abs(h(x)-h2(x))<1e-8
for k in (.4,1.3,3.):
    fs=Q(lambda x:f(x)*np.sin(k*x));fc=Q(lambda x:f(x)*np.cos(k*x));gc=Q(lambda x:g(x)*np.cos(k*x))
    e1=(ws*H*np.sin(k*xs)).sum()-fs*gc; e2=(ws*J*np.cos(k*xs)).sum()-fc*gc
    print(k,'sine err %.1e cosine err %.1e'%(e1,e2)); assert abs(e1)<1e-6 and abs(e2)<1e-6
# (iv) odd f, even g on the line: formulas hold for x<0 too, h odd, equal to half the full convolution
F=lambda x:x*np.exp(-x*x);G=lambda x:np.exp(-x*x/2)*(1+x*x)
for x in (-1.2,-.4,.7):
    full=.5*quad(lambda u:F(u)*G(x-u),-12,12)[0]
    a=.5*quad(lambda u:F(u)*(G(x-u)-G(x+u)),0,12)[0]; b=.5*quad(lambda u:G(u)*(F(x+u)+F(x-u)),0,12)[0]
    assert abs(full-a)<1e-9 and abs(full-b)<1e-9
print('all passed')
