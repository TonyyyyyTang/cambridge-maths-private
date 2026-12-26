import sympy as sp, numpy as np
from scipy.linalg import expm
x,y,t=sp.symbols('x y t',real=True); g,h,f=sp.symbols('g h f',positive=True); k,w,A=sp.symbols('k omega A')
u,v,n=[sp.Function(s)(x,y,t) for s in 'uvn']
ev={u.diff(t):f*v-g*n.diff(x),v.diff(t):-f*u-g*n.diff(y),n.diff(t):-h*(u.diff(x)+v.diff(y))}
z=v.diff(x)-u.diff(y); Q=z-f*n/h
# d/dt of derivatives: build explicitly
ut,vt,nt=[ev[a] for a in ev]
Qt=vt.diff(x)-ut.diff(y)-f*nt/h; assert sp.expand(Qt)==0
ntt=-h*(ut.diff(x)+vt.diff(y))
assert sp.expand(ntt-g*h*(n.diff(x,2)+n.diff(y,2))+f**2*n+h*f*Q)==0; print('Q_t=0 and forced Klein-Gordon equation verified')
M=sp.Matrix([[sp.I*w,-f,sp.I*g*k],[f,sp.I*w,0],[sp.I*h*k,0,sp.I*w]])
print('det =',sp.factor(M.det())); assert sp.expand(M.det()+sp.I*w*(w**2-f**2-g*h*k**2))==0
s=M.subs(w,sp.sqrt(f**2+g*h*k**2)).subs({f:2,g:3,h:5,k:7}).nullspace()[0]
print('Q on wave mode:',sp.simplify(sp.I*7*s[1]-sp.Rational(2,5)*s[2])); assert sp.simplify(sp.I*7*s[1]-sp.Rational(2,5)*s[2])==0
# initial value test: Q=0 data at one wavenumber evolves with eta'' = -w^2 eta
gg,hh,ff=1.3,.7,.9
for kk in (.1,1.,10.):
    L=np.array([[0,ff,-1j*gg*kk],[-ff,0,0],[-1j*hh*kk,0,0]]); n0=1.; v0=ff*n0/hh/(1j*kk); Y=np.array([.4,v0,n0],complex); W=np.sqrt(ff**2+gg*hh*kk**2); T=2.3
    got=(expm(L*T)@Y)[2]; exact=n0*np.cos(W*T)-1j*hh*kk*.4*np.sin(W*T)/W; assert abs(got-exact)<1e-9
    cp=W/kk; cg=((np.sqrt(ff**2+gg*hh*(kk+1e-5)**2)-W)/1e-5); print(f'k={kk}: c_p={cp:.4f} c_g={cg:.4f} sqrt(gh)={np.sqrt(gg*hh):.4f} c_p c_g/(gh)={cp*cg/gg/hh:.4f}')
print('ALL PASSED')
