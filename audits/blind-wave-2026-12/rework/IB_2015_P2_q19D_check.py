import numpy as np, sympy as sp
h,t,z=sp.symbols('h t z')
c=sp.symbols('c0:5')
y=lambda s:sum(c[k]*s**k/sp.factorial(k) for k in range(5))
yp=lambda s:sp.diff(y(z),z).subs(z,s)
L=sp.expand(y(h)-y(0)-h*(t*yp(0)+(1-t)*yp(h)))
print('LTE h^2:',sp.factor(L.coeff(h,2)),' h^3:',sp.factor(L.coeff(h,3)),' h^3 at 1/2:',L.coeff(h,3).subs(t,sp.Rational(1,2)))
assert L.coeff(h,0)==0 and L.coeff(h,1)==0
rng=np.random.default_rng(0)
for th in [0,.2,.45,.5,.55,.7,1]:
    Z=(rng.uniform(-30,30,200000)+1j*rng.uniform(-30,30,200000))*rng.uniform(0,1,200000)**2
    # iterate the recurrence itself, solving the implicit equation each step
    w=np.ones_like(Z)
    for _ in range(3): w=w*(1+th*Z)/(1-(1-th)*Z)
    S=abs(w)<1
    if th<.5: D=abs(Z-1/(1-2*th))>1/(1-2*th)
    elif th==.5: D=Z.real<0
    else: D=abs(Z+1/(2*th-1))<1/(2*th-1)
    A=S[Z.real<0].all()
    print(th,'mismatch',int((S!=D).sum()),'A-stable on sample',bool(A)); assert (S==D).all() and A==(th<=.5)
# observed order on y'=-y^2+cos t
def run(th,N):
    H=2/N;y=1.;s=0.
    f=lambda s,y:-y*y+np.cos(s)
    for _ in range(N):
        b=y+H*th*f(s,y); s+=H; k=H*(1-th)     # y=b+k(cos s-y^2)
        q=b+k*np.cos(s); y=q if k==0 else (-1+np.sqrt(1+4*k*q))/(2*k)
    return y
for th in [0,.3,.5,.8,1]:
    a,b,d=run(th,200),run(th,400),run(th,800); p=np.log2(abs((a-b)/(b-d)))
    print('observed order theta',th,round(p,3)); assert abs(p-(2 if th==.5 else 1))<.05
