import sympy as sp, numpy as np
h,a,w=sp.symbols('h a w')
rho=w**3+(2*a-3)*(w**2-w)-1
assert sp.expand(rho-(w-1)*(w**2+2*(a-1)*w+1))==0
for s,name in((-1,'printed minus'),(1,'plus')):
    e=sp.series(rho.subs(w,sp.exp(h))-h*a*(sp.exp(2*h)+s*sp.exp(h)),h,0,6).removeO().expand()
    print(name,[sp.factor(e.coeff(h,k)) for k in range(6)],' a=6:',[e.coeff(h,k).subs(a,6) for k in range(6)])
print('roots modulus'); 
for A in (-1,-.01,0,.01,.5,1,1.99,2,2.01,6): 
    r=np.roots([1,2*A-3,3-2*A,-1]); print(A,np.round(abs(r),4))
def run(A,s,N,T=2.):
    H=T/N; y=[np.exp(-k*H) for k in range(3)]; f=lambda v:-v
    for n in range(N-2): y.append(-(2*A-3)*(y[n+2]-y[n+1])+y[n]+H*A*(f(y[n+2])+s*f(y[n+1])))
    return max(abs(np.array(y)-np.exp(-H*np.arange(N+1))))
for A in (.25,.5,1,1.5,1.9):
    E=[run(A,1,N) for N in (200,400,800,1600)]; o=np.log2(np.array(E[:-1])/E[1:]); print('plus a',A,'orders',o); assert abs(o[-1]-2)<.15
for A in (-.5,2.5,6): 
    E=[run(A,1,N) for N in (50,100,200)]; print('plus a',A,'errors',E); assert E[-1]>1
for A in (.5,1,1.5):
    E=[run(A,-1,N) for N in (200,800,3200)]; print('printed minus a',A,'errors',E); assert E[-1]>.5
print('PASS')
