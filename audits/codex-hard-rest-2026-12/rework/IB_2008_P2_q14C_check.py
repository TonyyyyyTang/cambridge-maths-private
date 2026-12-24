import numpy as np, sympy as sp
z=sp.symbols('z')
s=sp.series(1/(sp.exp(z)-1),z,0,3).removeO()
assert sp.simplify(s-(1/z-sp.Rational(1,2)+z/12))==0
M=1/(1-np.exp(-1))
for n in range(1,9):
    N=20000; R=(2*n+1)*np.pi
    # coefficients at two radii inside the annulus, from contour integrals of f alone
    for rad in (R,(2*n+0.6)*np.pi):
        w=rad*np.exp(2j*np.pi*(np.arange(N)+.5)/N); f=1/(np.exp(w)-1)
        c={j:np.mean(f*w**(-j)) for j in (-1,0,1)}
        S=sum(1/r**2 for r in range(1,n+1))
        assert abs(c[-1]-(2*n+1))<1e-8 and abs(c[0]+.5)<1e-8
        assert abs(c[1]-(1/12-S/(2*np.pi**2)))<1e-8
    w=R*np.exp(1j*np.linspace(0,2*np.pi,200001))
    m=np.max(1/abs(np.exp(w)-1)); assert m<=M
    assert abs(1/12-S/(2*np.pi**2))<=M/R
    # f2 bounded near its removable singularities
    for r in range(-n,n+1):
        p=2j*np.pi*r+1e-4*np.exp(1j*np.linspace(0,6,9))
        f2=1/(np.exp(p)-1)-1/p-sum(2*p/(p*p+4*np.pi**2*k*k) for k in range(1,n+1))
        assert np.max(abs(f2))<5
print("Laurent coefficients, removable singularities, bound M/R: all pass")
