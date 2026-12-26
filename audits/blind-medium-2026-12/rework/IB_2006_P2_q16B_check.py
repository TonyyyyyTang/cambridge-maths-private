from sympy import *
r=symbols('r',positive=True); e,m,eps,h=symbols('e m epsilon0 hbar',positive=True)
a=e**2*m/(2*pi*eps*h**2)
for N in range(1,7):
    E=-m*e**4/(32*pi**2*eps**2*h**2*N**2)
    b=simplify(sqrt(-2*m*E)/h); assert simplify(b-a/(2*N))==0
    # scaled: a=2N, b=1
    A,B=2*N,1; c=[Integer(1)]
    for n in range(N+2): c.append((2*B*(n+1)-A)*c[n]/((n+1)*(n+2)))
    assert c[N-1]!=0 and all(k==0 for k in c[N:])
    psi=exp(-B*r)*sum(ck*r**k for k,ck in enumerate(c))
    assert simplify(diff(psi,r,2)+2*diff(psi,r)/r+A*psi/r-B**2*psi)==0
    I0=integrate(expand(psi**2*r**2),(r,0,oo)); assert I0.is_finite and I0>0
    print(N,"ODE ok, energy ok, int r^2 psi^2 =",I0)
print("PASS")
