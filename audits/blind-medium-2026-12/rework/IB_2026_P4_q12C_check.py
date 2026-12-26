import numpy as np
from scipy.integrate import quad,solve_ivp
def g(t,G,w):
    if G>w: k=np.sqrt(G*G-w*w); return np.exp(-G*t)*np.sinh(k*t)/k
    if G<w: k=np.sqrt(w*w-G*G); return np.exp(-G*t)*np.sin(k*t)/k
    return t*np.exp(-G*t)
f=lambda t:np.cos(3*t)+t
F=lambda s:s/(s*s+9)+1/s**2
for G,w in ((2.,1.2),(.4,1.5),(1.1,1.1)):
    for s in (.7,2.): assert abs(quad(lambda t:g(t,G,w)*np.exp(-s*t),0,80,limit=400)[0]-1/(s*s+2*G*s+w*w))<1e-8
    for y0,v0 in ((0,1.7),(-.8,.6)):
        sol=solve_ivp(lambda t,y:[y[1],f(t)-2*G*y[1]-w*w*y[0]],(0,40),[y0,v0],rtol=1e-11,atol=1e-12,dense_output=True)
        for t in (.5,2.,6.):
            d=1e-5; gd=(g(t+d,G,w)-g(t-d,G,w))/2/d
            y=quad(lambda u:g(t-u,G,w)*f(u),0,t,epsabs=1e-12)[0]+v0*g(t,G,w)+y0*(gd+2*G*g(t,G,w))
            assert abs(y-sol.sol(t)[0])<1e-7
        s=1.3; Y=quad(lambda t:sol.sol(t)[0]*np.exp(-s*t),0,40,limit=400)[0]
        assert abs(Y-(F(s)+(s+2*G)*y0+v0)/(s*s+2*G*s+w*w))<1e-7
    print("regime gamma=%g omega=%g ok"%(G,w))
print("PASS")
