import numpy as np, sympy as sp
from scipy.integrate import quad
# transforms by direct quadrature from the definition; f2 built by numerical convolution
f1=lambda x: 1.0 if abs(x)<=.5 else 0.0
def f2(x):
    lo,hi=max(-.5,x-.5),min(.5,x+.5)
    return quad(lambda t:f1(t)*f1(x-t),lo,hi)[0] if hi>lo else 0.0
for x in (-1.3,-.7,0,.2,.95): assert abs(f2(x)-max(1-abs(x),0))<1e-9
for l in (.3,1.7,5.,11.):
    a=quad(lambda x:np.cos(l*x),-.5,.5)[0]
    b=2*quad(lambda x:f2(x)*np.cos(l*x),0,1)[0]
    assert abs(a-2*np.sin(l/2)/l)<1e-9 and abs(b-(2*np.sin(l/2)/l)**2)<1e-7
# integral, independently of Parseval
L=400
v=2*sum(quad(lambda y:np.sinc(y/np.pi)**4,k,k+1)[0] for k in range(L))
assert abs(v-2*np.pi/3)<2/(3*L**3)+1e-9
y=sp.symbols('y',positive=True)
print("numeric",v,"2pi/3",2*np.pi/3)
print("sympy",sp.integrate(sp.sin(y)**4/y**4,(y,0,sp.oo))*2)
print("PASS")
