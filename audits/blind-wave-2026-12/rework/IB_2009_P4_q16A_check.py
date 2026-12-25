import sympy as sp, numpy as np
from scipy.integrate import solve_bvp, quad
x,s,x0=sp.symbols('x xi x0',positive=True)
y1=sp.exp(-x)-sp.exp(-2*x); y2=sp.exp(-x)-sp.exp(1-2*x)
W=sp.simplify(y1*sp.diff(y2,x)-y2*sp.diff(y1,x)); print('W-(e-1)e^{-3x}:',sp.simplify(W-(sp.E-1)*sp.exp(-3*x)))
L=lambda y:sp.simplify(sp.diff(y,x,2)+3*sp.diff(y,x)+2*y)
Gl=(sp.exp(-x)-sp.exp(-2*x))*(sp.exp(2*s)-sp.exp(1+s))/(sp.E-1)
Gr=(sp.exp(-x)-sp.exp(1-2*x))*(sp.exp(2*s)-sp.exp(s))/(sp.E-1)
print('ODE',L(Gl),L(Gr),'BC',sp.simplify(Gl.subs(x,0)),sp.simplify(Gr.subs(x,1)),'cont',sp.simplify((Gl-Gr).subs(x,s)),'jump',sp.simplify(sp.diff(Gr-Gl,x).subs(x,s)))
yc=-(sp.exp(-x)-sp.exp(-2*x))*(sp.E-sp.exp(x0))**2/(sp.E-1)
print('integral=closed:',sp.simplify(sp.expand(2*sp.integrate(sp.expand(Gl),(s,x0,1))-yc)))
# independent: solve BVP by matched exponentials, no Green's function
c=0.4
M=np.zeros((4,4));R=np.zeros(4);E=np.exp
M[0]=[1,1,0,0];M[1]=[0,0,E(-1),E(-2)];R[1]=-1
M[2]=[E(-c),E(-2*c),-E(-c),-E(-2*c)];R[2]=1
M[3]=[-E(-c),-2*E(-2*c),E(-c),2*E(-2*c)]
a=np.linalg.solve(M,R)
for X in (.1,.25,.39): print(X,a[0]*E(-X)+a[1]*E(-2*X),float(yc.subs({x:X,x0:c})),2*quad(lambda q:float(Gl.subs({x:X,s:q})),c,1)[0])
