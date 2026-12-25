import numpy as np
from scipy.integrate import quad
from math import *
def co(f,n): 
    a=quad(lambda t:f(t)*cos(n*t),-pi,pi,epsabs=1e-10,limit=200)[0]/pi
    b=quad(lambda t:f(t)*sin(n*t),-pi,pi,epsabs=1e-10,limit=200)[0]/pi
    return a,b
F={'a':(lambda t:(t*t-pi*pi)**2, lambda n:(16*pi**4/15,0) if n==0 else (48*(-1)**(n+1)/n**4,0)),
'b':(exp, lambda n:(2*sinh(pi)/pi*(-1)**n/(1+n*n),-2*n*sinh(pi)/pi*(-1)**n/(1+n*n))),
'tcos':(lambda t:t*cos(t), lambda n:(0,0) if n==0 else (0,-.5) if n==1 else (0,(-1)**n*2*n/(n*n-1))),
'tsin':(lambda t:t*sin(t), lambda n:(2,0) if n==0 else (-.5,0) if n==1 else (2*(-1)**(n+1)/(n*n-1),0))}
for k,(f,c) in F.items():
    e=max(max(abs(np.array(co(f,n))-np.array(c(n)))) for n in range(9))
    print(k,"max coefficient error n<=8:",e); assert e<1e-8
# complex coefficients of theta e^{i theta}
for n in range(-6,7):
    re=quad(lambda t:t*cos((1-n)*t),-pi,pi)[0]/2/pi; im=quad(lambda t:t*sin((1-n)*t),-pi,pi)[0]/2/pi
    c=0 if n==1 else 1j*(-1)**(n-1)/(n-1)
    assert abs(re+1j*im-c)<1e-9
print("complex coefficients (c): ok")
N=10**6; s=sum(1/(1+n*n) for n in range(1,N+1))+1/(N+.5)
print("sum 1/(1+n^2):",s,(pi/tanh(pi)-1)/2); assert abs(s-(pi/tanh(pi)-1)/2)<1e-10
n=np.arange(1,200001.)
print("(a) at theta=pi:",8*pi**4/15-48*np.sum(1/n**4)); 
v=sinh(pi)/pi*(1+2*np.sum(1/(1+n*n))); print("(b) at pi:",v,"average cosh pi",cosh(pi)); assert abs(v-cosh(pi))<1e-3
m=n[1:]; sg=np.where(m%2==0,-1.,1.)
v=1+.5-2*np.sum(1/(m*m-1)); print("theta sin theta series at pi:",v); assert abs(v)<1e-4
