"""Blind audit checks for IB/complex-methods/sheet-1/qx16 (circular isotherms)."""
import sympy as sp
x,y=sp.symbols('x y',positive=True); A,B,C,k=sp.symbols('A B C k',real=True)
s=sp.symbols('s',positive=True); F=sp.Function('F')
lap=lambda g:sp.diff(g,x,2)+sp.diff(g,y,2)
L=sp.simplify(lap(F(x**2+y**2)).doit())
G=sp.dsolve(4*s*F(s).diff(s,2)+4*F(s).diff(s),F(s)); print(G)
T=A*sp.log(x**2+y**2)/2+B; V=A*sp.atan(y/x)+C
assert sp.simplify(lap(T))==0 and sp.simplify(lap(V))==0
g=s**3; assert sp.simplify(lap((x**2+y**2)**3)-(4*s*sp.diff(g,s,2)+4*sp.diff(g,s)).subs(s,x**2+y**2))==0
assert sp.simplify(sp.diff(T,x)-sp.diff(V,y))==0 and sp.simplify(sp.diff(T,y)+sp.diff(V,x))==0
q=[-k*sp.diff(T,x),-k*sp.diff(T,y)]
assert sp.simplify(q[0]*y-q[1]*x)==0
assert sp.simplify(q[0]*x+q[1]*y+k*A)==0     # q.r = -kA -> flux 2 pi r * (-kA/r)
assert sp.simplify(sp.diff(T,x)*sp.diff(V,x)+sp.diff(T,y)*sp.diff(V,y))==0
print("harmonic, Cauchy-Riemann, radial flux -kA/r, orthogonality: ok")
