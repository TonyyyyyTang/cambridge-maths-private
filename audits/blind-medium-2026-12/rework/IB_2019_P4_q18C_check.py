import numpy as np, sympy as sp
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
x=sp.symbols('x',real=True);f,g,h=sp.symbols('f g h',positive=True);q1,q2=sp.symbols('q1 q2',real=True)
R=sp.sqrt(g*h)/f
L=-h*q1/f+h*(q1-q2)/(2*f)*sp.exp(x/R); P=-h*q2/f-h*(q1-q2)/(2*f)*sp.exp(-x/R)
for e,qq in((L,q1),(P,q2)): print('ODE',sp.simplify(e.diff(x,2)-f**2/(g*h)*e-f*qq/g)==0)
print('continuity',sp.simplify((L-P).subs(x,0))==0,sp.simplify((L-P).diff(x).subs(x,0))==0)
print('v',sp.simplify(g/f*L.diff(x)-R/2*(q1-q2)*sp.exp(x/R))==0)
# independent finite-difference solution with eta'=0 far away, no matching imposed
F,G,H,a,b=1.3,2.1,0.7,0.9,-0.4; Rn=np.sqrt(G*H)/F
N=40001;X=np.linspace(-15*Rn,15*Rn,N);dx=X[1]-X[0]
qv=np.where(X<0,a,b).astype(float);qv[N//2]=(a+b)/2
D=diags([1.,-2.-dx**2/Rn**2,1.],[-1,0,1],shape=(N,N)).tolil();D[0,1]=2;D[-1,-2]=2
et=spsolve(D.tocsr(),dx**2*F/G*qv)
ex=np.where(X<0,-H*a/F+H*(a-b)/(2*F)*np.exp(-abs(X)/Rn),-H*b/F-H*(a-b)/(2*F)*np.exp(-abs(X)/Rn))
vn=G/F*np.gradient(et,X)
print('max err eta,v',abs(et-ex).max(),abs(vn-Rn/2*(a-b)*np.exp(-abs(X)/Rn)).max())
