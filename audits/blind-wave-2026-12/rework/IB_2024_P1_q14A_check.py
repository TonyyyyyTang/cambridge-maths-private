import sympy as sp
r,h,m,e,ep=sp.symbols('r hbar m e epsilon0',positive=True)
a=4*sp.pi*ep*h**2/(m*e**2)
for l in range(0,6):
    R=r**l*sp.exp(-r/(a*(l+1)))
    HR=-h**2/(2*m*r**2)*sp.diff(r**2*sp.diff(R,r),r)+h**2*l*(l+1)/(2*m*r**2)*R-e**2/(4*sp.pi*ep*r)*R
    E=-e**2/(8*sp.pi*ep*a*(l+1)**2)
    assert sp.simplify(HR/R-E)==0
    A=sp.symbols('A',positive=True)
    w=(r**l*sp.exp(-r/(A*(l+1))))**2*r**2
    mean=sp.integrate(r*w,(r,0,sp.oo))/sp.integrate(w,(r,0,sp.oo))
    print(l,"E ok; matches given E:",sp.simplify(E+e**2/(72*sp.pi*ep*a))==0,"; <r>/a =",sp.simplify(mean/A), "; L/hbar =",sp.sqrt(l*(l+1)))
