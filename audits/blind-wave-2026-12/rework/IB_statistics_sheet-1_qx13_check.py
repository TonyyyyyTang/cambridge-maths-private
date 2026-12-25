# The claim is a theorem; this tests both directions on examples.
import sympy as sp, numpy as np
x,y,t=sp.symbols('x y t',real=True); th=sp.symbols('theta',positive=True); xp,yp=sp.symbols('xp yp',positive=True)
# N(theta,1)^2, T=x+y ~ N(2theta,2): ratio f_X/f_T(T) free of theta
fX=sp.exp(-((x-th)**2+(y-th)**2)/2)/(2*sp.pi); fT=lambda u:sp.exp(-(u-2*th)**2/4)/sp.sqrt(4*sp.pi)
r=sp.simplify(fX/fT(x+y)); assert sp.simplify(sp.diff(r,th))==0
# Exp(theta)^2, T=x+y ~ Gamma(2,theta)
r2=sp.simplify(th**2*sp.exp(-th*(xp+yp))/(th**2*(xp+yp)*sp.exp(-th*(xp+yp)))); assert sp.diff(r2,th)==0
# non-sufficient T=x: ratio depends on theta
r3=fX/(sp.exp(-(x-th)**2/2)/sp.sqrt(2*sp.pi)); assert sp.simplify(sp.diff(r3,th))!=0
# theta-dependent support, U[0,theta]^2, T=max: conditional law of min/max given T in a bin is the same for two thetas
rng=np.random.default_rng(1); out=[]
for a in (1.,1.7):
    s=rng.uniform(0,a,(2,3000000)); T=s.max(0); k=(T>.6)&(T<.65); w=(s.min(0)/T)[k]; out.append([w.mean(),(w<.3).mean(),(s[0]>s[1])[k].mean()])
print(r,'|',r2); print(np.round(out,4)); assert np.allclose(out[0],out[1],atol=.01)
print('OK')
