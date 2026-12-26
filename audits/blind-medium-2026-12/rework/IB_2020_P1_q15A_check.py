import sympy as sp, numpy as np
x,a=sp.symbols('x a',positive=True)
p=lambda n:sp.sqrt(2/a)*sp.sin(n*sp.pi*x/a)
M=lambda m,n:sp.simplify(sp.integrate(x*p(m)*p(n),(x,0,a)))
print(M(1,1),M(2,2),M(1,2)); assert M(1,1)==a/2==M(2,2) and sp.simplify(M(1,2)+16*a/(9*sp.pi**2))==0
# independent time evolution: finite-difference H (hbar=m=a=1), evolve by expm of the discretised H
N=400; X=np.arange(1,N)/N; dx=1/N
H=(np.diag(np.full(N-1,1.))-np.diag(np.full(N-2,.5),1)-np.diag(np.full(N-2,.5),-1))/dx**2
E,V=np.linalg.eigh(H); print('E1,E2',E[:2],np.pi**2/2,2*np.pi**2)
assert np.allclose(E[:2],[np.pi**2/2,2*np.pi**2],rtol=1e-4)
rng=np.random.default_rng(3); w=3*np.pi**2/2
for j in range(6):
    c=rng.normal(size=2)+1j*rng.normal(size=2)
    if j==5: c=np.array([1,1j])
    c/=np.linalg.norm(c); P0=np.sqrt(2)*(c[0]*np.sin(np.pi*X)+c[1]*np.sin(2*np.pi*X)); b=V.T@P0; mx=0
    for t in np.linspace(0,1,60):
        P=V@(np.exp(-1j*E*t)*b); xb=(abs(P)**2*X).sum()*dx
        th=.5-32/(9*np.pi**2)*(np.conj(c[0])*c[1]*np.exp(-1j*w*t)).real
        assert abs(xb-th)<1e-3; mx=max(mx,abs(xb-.5))
        pr=abs(V[:,:2].T@P)**2*dx; assert np.allclose(pr,abs(c)**2,atol=1e-6)
    print('max dev',mx,'bound',16/(9*np.pi**2)); assert mx<=16/(9*np.pi**2)+1e-6
print('PASS')
