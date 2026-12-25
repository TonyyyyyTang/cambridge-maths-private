"""Solve for p_n from the ODE with unknown mu; compute transforms by integration."""
import sympy as sp
x,l=sp.symbols('x lambda',real=True); mu=sp.symbols('mu')
for n in range(6):
    c=sp.symbols('c0:%d'%n) if n else ()
    p=x**n+sum(ci*x**i for i,ci in enumerate(c)); f=p*sp.exp(-x**2/2)
    e=sp.Poly(sp.expand(sp.simplify((f.diff(x,2)-x**2*f-mu*f)*sp.exp(x**2/2))),x)
    sol=sp.solve(e.coeffs(),[mu,*c],dict=True)
    assert len(sol)==1 and sol[0][mu]==-(2*n+1)      # unique monic p_n, unique mu
    f=f.subs(sol[0])
    F=sum(sp.integrate(f*g,(x,-sp.oo,sp.oo))*k for g,k in((sp.cos(l*x),1),(sp.sin(l*x),-sp.I)))
    assert sp.simplify(sp.expand(F-sp.sqrt(2*sp.pi)*(-sp.I)**n*f.subs(x,l)))==0
    assert sp.simplify(F.diff(l,2)-l**2*F+(2*n+1)*F)==0
    print(n,"mu=",sol[0][mu],"p=",sp.expand(p.subs(sol[0])),"c_n= sqrt(2pi)*",(-sp.I)**n)
print("ALL OK")
