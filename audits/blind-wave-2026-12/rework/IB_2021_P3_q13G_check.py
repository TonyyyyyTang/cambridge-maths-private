import numpy as np
gx,gw=np.polynomial.legendre.leggauss(400)
def arc(c,r,a,b):
    t=(b-a)/2*gx+(a+b)/2
    return c+r*np.exp(1j*t), (b-a)/2*gw*1j*r*np.exp(1j*t)
# power series of a Cauchy-type integral, phi merely continuous
lam,dl=arc(0,1,0,2); phi=abs(lam-1)+np.conj(lam)
F=lambda z:(phi*dl/(lam-z)).sum()
a=.2-.3j;d=abs(lam-a).min();z=a+.5*d*np.exp(1j)
S=sum((phi*dl/(lam-a)**(n+1)).sum()*(z-a)**n for n in range(80)); print("series err",abs(S-F(z))); assert abs(S-F(z))<1e-12
# derivative formula
f=lambda z:np.exp(z)/(z-3); df=lambda z:np.exp(z)/(z-3)-np.exp(z)/(z-3)**2
t=np.arange(400)*2*np.pi/400;l=.5+1.5*np.exp(1j*t);z=1.2+.9j
v=(f(l)*1j*(l-.5)/(l-z)**2).sum()*2*np.pi/400/(2j*np.pi); print("deriv err",abs(v-df(z))); assert abs(v-df(z))<1e-9
# lens splitting: D1=D(0,1), D2=D(1,1), f with poles inside D1\D2 and D2\D1
g=lambda z:1/(z+.4)+2/(z-1.4)**2+np.exp(z)
e=.1;R=1+e; # enlarged discs, corners at x=1/2
y=np.sqrt(R*R-.25);al=np.arctan2(y,.5)
l1,d1=arc(0,R,-al,al); l2,d2=arc(1,R,np.pi-al,np.pi+al)
f1=lambda z:(g(l1)*d1/(l1-z)).sum()/(2j*np.pi)
f2=lambda z:(g(l2)*d2/(l2-z)).sum()/(2j*np.pi)
for z in (.5,.1+.1j,.9-.2j,.5+.8j): 
    err=abs(f1(z)+f2(z)-g(z));print("split err",z,err);assert err<1e-6
# f1 is holomorphic on all of D1 (mean value about the pole -0.4 of f), f2 on D2
for h,c in((f1,-.4),(f2,1.4)):
    m=np.mean([h(c+.3*np.exp(1j*s)) for s in t]); print("mean value err",abs(m-h(c)));assert abs(m-h(c))<1e-9
print("OK")
