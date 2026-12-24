# Compare the half-plane formula with an independent sine-series solution in the strip (no conformal map used).
import numpy as np
from scipy.integrate import quad
def formula(f,x,y):
    xi=np.sin(x/4)*np.cosh(y/4); eta=np.cos(x/4)*np.sinh(y/4)
    g=lambda s: eta/np.pi*f(4*np.arcsin(s))/(eta**2+(xi-s)**2)
    return quad(g,-1,1,points=[min(max(xi,-.999),.999)],limit=400,epsabs=1e-11)[0]
def series(f,x,y,N=60):
    t=0
    for n in range(1,N+1):
        b=quad(lambda s:f(s)*np.sin(n*(s+2*np.pi)/4),-2*np.pi,2*np.pi,limit=400)[0]/(2*np.pi)
        t+=b*np.sin(n*(x+2*np.pi)/4)*np.exp(-n*y/4)
    return t
fs={'sin(x/4)':lambda x:np.sin(x/4),'generic':lambda x:np.exp(x/5)*(1+x)}
for k,f in fs.items():
    for x,y in [(1,2.),(-4,3.),(5.5,1.8),(0.3,6.)]:
        a,b=formula(f,x,y),series(f,x,y); print(k,x,y,a,b); assert abs(a-b)<1e-7
f=fs['sin(x/4)']
print('F(xi)=xi:',max(abs(f(4*np.arcsin(s))-s) for s in np.linspace(-1,1,21)))
print('base y=1e-3:',formula(f,2.,1e-3),f(2.)); assert abs(formula(f,2.,1e-3)-f(2.))<1e-3
print('side:',formula(f,2*np.pi-1e-6,1.)); assert abs(formula(f,2*np.pi-1e-6,1.))<1e-4
print('PASS')
