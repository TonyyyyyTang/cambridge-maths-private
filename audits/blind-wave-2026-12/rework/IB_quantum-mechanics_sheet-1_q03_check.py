import sympy as sp
from scipy import constants as C
v,r,h,m,c,e,eps=sp.symbols('v r hbar m c e epsilon0',positive=True); n=sp.symbols('n',positive=True)
k=e**2/(4*sp.pi*eps); al=k/(h*c)
S=sp.solve([m*v**2/r-k/r**2,m*v*r-n*h],[v,r],dict=True); assert len(S)==1; S=S[0]
assert sp.simplify((m*v**2/2-k/r).subs(S)+m*c**2*al**2/(2*n**2))==0
assert sp.simplify(S[v]-al*c/n)==0 and sp.simplify(S[r]-n**2*h/(m*c)/al)==0
a=C.alpha; r0=C.hbar/(C.m_e*C.c)/a; Emax=C.m_e*C.c**2*a**2/2; lam=C.h*C.c/Emax
print("r0",r0,"CODATA a0",C.physical_constants['Bohr radius'][0]); print("Emax/eV",Emax/C.e,"lambda_min",lam,"1/R_inf",1/C.Rydberg)
print("lambda_min/r0",lam/r0,"4pi/alpha",4*C.pi/a,"v1/c",a)
assert abs(lam*C.Rydberg-1)<1e-6 and abs(lam/r0*a/(4*C.pi)-1)<1e-9
print("PASS")
