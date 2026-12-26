import sympy as sp, numpy as np
x=sp.symbols('x',real=True); w,h=sp.symbols('omega hbar',positive=True)
al=w/(2*h)
# polynomial solutions built from the recurrence: verify Schrodinger eq directly, and parity
def f(n):
    a=[0]*(n+3); a[n%2]=sp.Integer(1); E=h*w*(n+sp.Rational(1,2))
    for k in range(n%2,n+1,2):
        a[k+2]=sp.simplify(a[k]*(w*(2*k+1)/h-2*E/h**2)/((k+1)*(k+2)))
    assert a[n+2]==0 and a[n]!=0
    return sum(a[k]*x**k for k in range(n+1))
for n in range(7):
    p=f(n)*sp.exp(-al*x**2)
    r=-h**2/2*sp.diff(p,x,2)+w**2*x**2*p/2-h*w*(n+sp.Rational(1,2))*p
    assert sp.simplify(r*sp.exp(al*x**2))==0 and sp.expand(f(n).subs(x,-x)-(-1)**n*f(n))==0
print("n=0..6: psi_n solves TISE with E=(n+1/2)hbar w, parity (-1)^n")
# independent spectrum: finite differences, hbar=1, w=1.7
W=1.7;N=1500;g=np.linspace(-8,8,N);d=g[1]-g[0]
H=np.diag(1/d**2+W**2*g**2/2)+np.diag(-.5/d**2*np.ones(N-1),1)+np.diag(-.5/d**2*np.ones(N-1),-1)
e,v=np.linalg.eigh(H); print("E_n/(hbar w):",np.round(e[:6]/W,4)); assert np.allclose(e[:6]/W,np.arange(6)+.5,atol=2e-3)
# evolve an even and a non-even state with the exact eigenvectors
def dens(p,t): return abs(v[:,:200]@(np.exp(-1j*W*(np.arange(200)+.5)*t)*(v[:,:200].T@p)))**2
T=np.pi/W
ev=np.exp(-(g-1)**2)+np.exp(-(g+1)**2); od=np.exp(-(g-1)**2)
for nm,p in(("even",ev),("not even",od)):
    print(nm,"max density change after pi/w:",abs(dens(p,.3+T)-dens(p,.3)).max(),"after pi/2w:",abs(dens(p,.3+T/2)-dens(p,.3)).max())
assert abs(dens(ev,.3+T)-dens(ev,.3)).max()<1e-9
# growth of a non-terminating series (eps=2E/hw=2.3): f e^{-y^2/2} grows
import mpmath as mp
F=lambda y: mp.hyp1f1((1-2.3)/4,.5,y*y)*mp.exp(-y*y/2)
print("non-eigenvalue even solution at y=3,5,7:",[mp.nstr(F(y),5) for y in(3,5,7)])
