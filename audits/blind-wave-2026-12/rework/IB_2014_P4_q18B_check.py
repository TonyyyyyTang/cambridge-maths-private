import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
x,y,t=sp.symbols('x y t',real=True); f,g,h0,k,e0=sp.symbols('f g h0 k eta0',positive=True)
U,V,N=[sp.Function(n)(x,y,t) for n in 'UVN']
m1=sp.diff(U,t)-f*V+g*sp.diff(N,x); m2=sp.diff(V,t)+f*U+g*sp.diff(N,y); mc=sp.diff(N,t)+h0*(sp.diff(U,x)+sp.diff(V,y))
Q=sp.diff(V,x)-sp.diff(U,y)-N*f/h0
print('Q_t is curl(momentum)-(f/h0)mass:',sp.simplify(sp.diff(Q,t)-(sp.diff(m2,x)-sp.diff(m1,y)-f/h0*mc))==0)
# eta equation = combination of div(momentum), d/dt mass, and Q
KG=sp.diff(N,t,2)-g*h0*(sp.diff(N,x,2)+sp.diff(N,y,2))+f**2*N
comb=sp.diff(mc,t)-h0*(sp.diff(m1,x)+sp.diff(m2,y))-f*h0*Q
print('KG identity:',sp.simplify(sp.expand(KG-comb))==0)
c=sp.sqrt(g*h0+f**2/k**2); th=k*(x-c*t)
eta=e0*sp.cos(th); u=c*e0/h0*sp.cos(th); v=f*e0/(h0*k)*sp.sin(th)
s={U:u,V:v,N:eta}
print('wave residuals:',[sp.simplify(q.subs(s).doit()) for q in (m1,m2,mc,Q,KG)])
# numerical trajectory for small amplitude
F,G,H,K,A=1.3,2.0,0.7,1.1,1e-5; C=np.sqrt(G*H+F**2/K**2)
def rhs(t,z):
    p=K*(z[0]-C*t); return [C*A/H*np.cos(p),F*A/(H*K)*np.sin(p)]
T=2*np.pi/(K*C); x0=0.4
s=solve_ivp(rhs,[0,T],[x0,0],rtol=1e-11,atol=1e-15,t_eval=np.linspace(0,T,400))
X=s.y[0]-s.y[0].min();Y=s.y[1]-s.y[1].min()
a=np.ptp(s.y[0])/2;b=np.ptp(s.y[1])/2
print('semi-axes/pred:',a/(A/(H*K)),b/(A*F/(H*K**2*C)),'ellipse dev',np.abs((X/a-1)**2+(Y/b-1)**2-1).max())
print('signed area <0 (clockwise):',0.5*np.sum(X[:-1]*Y[1:]-X[1:]*Y[:-1])<0)
