import numpy as np, sympy as sp
# 1. ODE, matching, mass
x,a,R,e=sp.symbols('x a R epsilon',positive=True)
inn=e*(1-sp.exp(-a/R)*sp.cosh(x/R)); out=e*sp.sinh(a/R)*sp.exp(-x/R)
z=lambda q: sp.simplify(q.rewrite(sp.exp))==0
assert z(-R**2*sp.diff(inn,x,2)+inn-e) and z(-R**2*sp.diff(out,x,2)+out)
assert z((inn-out).subs(x,a)) and z(sp.diff(inn-out,x).subs(x,a))
assert z(sp.integrate(inn,(x,0,a))+sp.integrate(out,(x,a,sp.oo))-a*e)
# 2. symbolic PV and evolution equation for the 2D system: substitute the time derivatives
X,Y,t,g,h,f=sp.symbols('X Y t g h f'); u,v,n=[sp.Function(s)(X,Y,t) for s in 'uvn']
D=sp.diff
ut=f*v-g*D(n,X); vt=-f*u-g*D(n,Y); nt=-h*(D(u,X)+D(v,Y))
assert sp.simplify(D(vt,X)-D(ut,Y)-f/h*nt)==0
ntt=-h*(D(ut,X)+D(vt,Y)); om=D(v,X)-D(u,Y)
assert sp.simplify(ntt-g*h*(D(n,X,2)+D(n,Y,2))+h*f*om)==0
# 3. exact spectral time evolution of original (u,v,eta) system from rest, late time vs formulas
G,H,F,A,E=9.0,0.5,1.5,1.0,0.01; Rn=np.sqrt(G*H)/F
L=1600.;N=2**17; xs=(np.arange(N)-N//2)*L/N; k=2*np.pi*np.fft.fftfreq(N,L/N)
eta0=np.where(abs(xs)<A,E,0.); eh=np.fft.fft(eta0)
def evolve(T):
    M=np.zeros((N,3,3),complex)
    M[:,0,1]=F;M[:,1,0]=-F;M[:,0,2]=-1j*k*G;M[:,2,0]=-1j*k*H
    S=np.diag([1,1,np.sqrt(G/H)])         # symmetrise: anti-Hermitian generator
    Ms=S@M@np.linalg.inv(S); w,V=np.linalg.eigh(1j*Ms)
    y0=np.zeros((N,3),complex); y0[:,2]=eh*S[2,2]
    c=np.einsum('nji,nj->ni',V.conj(),y0)*np.exp(-1j*w*T)
    y=np.einsum('nij,nj->ni',V,c); y[:,2]/=S[2,2]
    return np.fft.ifft(y,axis=0).real
ax=abs(xs)
einf=np.where(ax<A,E*(1-np.exp(-A/Rn)*np.cosh(np.minimum(ax,A)/Rn)),E*np.sinh(A/Rn)*np.exp(-ax/Rn))
B=G*E/(F*Rn)
vinf=-np.sign(xs)*np.where(ax<A,B*np.exp(-A/Rn)*np.sinh(np.minimum(ax,A)/Rn),B*np.sinh(A/Rn)*np.exp(-ax/Rn))
m=ax<6
for T in (20,80,300):
    y=evolve(T); r=[abs(y[m,0]).max()/B,abs(y[m,1]-vinf[m]).max()/B,abs(y[m,2]-einf[m]).max()/E]
    print("t",T,"max relative deviations u,v,eta for |x|<6:",np.round(r,5))
assert max(r)<0.02
print("PASS")
