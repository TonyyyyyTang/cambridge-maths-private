import numpy as np
from scipy.integrate import solve_ivp
from sympy import symbols,Function,diff,simplify
# 1. W'=0 identity from psi''=k(V-E)psi
x,E,k=symbols('x E k'); V=Function('V')(x); a=Function('a')(x); b=Function('b')(x)
W=a*b.diff(x)-b*a.diff(x)
dW=W.diff(x).subs({a.diff(x,2):k*(V-E)*a,b.diff(x,2):k*(V-E)*b}); assert simplify(dW)==0; print("W'=0: ok")
# 2. V=x^2, E=1 (hbar^2/2m=1): second solution with W=1 grows, so is not normalisable
f=lambda t,y:[y[1],(t*t-1)*y[0]]
s1=solve_ivp(f,[0,4],[1,0],rtol=1e-11,atol=1e-13); s2=solve_ivp(f,[0,4],[0,1],rtol=1e-11,atol=1e-13)
print("x^2: psi1(4)=%.3e (bound) psi2(4)=%.3e (grows); W(4)=%.6f"%(s1.y[0,-1],s2.y[0,-1],s1.y[0,-1]*s2.y[1,-1]-s2.y[0,-1]*s1.y[1,-1]))
assert abs(s1.y[0,-1])<1e-3 and s2.y[0,-1]>100
# 3. V=-x^4, E=0: both independent solutions decay like 1/x, so both are L^2 while W=1
g=lambda t,y:[y[1],-t**4*y[0]]
t=np.linspace(0,20,200001)
for y0 in ([1,0],[0,1]):
    s=solve_ivp(g,[0,20],y0,t_eval=t,rtol=1e-9,atol=1e-11,method='DOP853'); q=s.y[0]
    I=lambda X:float(np.sum(q[t<=X]**2)*(t[1]-t[0]))
    print("-x^4, data",y0,": sup|x psi| on [2,20]=%.3f, int psi^2 to 5,10,20 = %.4f %.4f %.4f"%(np.max(abs(t*q)[t>2]),I(5),I(10),I(20)))
    assert np.max(abs(t*q)[t>2])<3 and I(20)-I(10)<.2
