from sympy import *
import numpy as np
from scipy.linalg import eigh_tridiagonal
x=symbols('x',real=True); c=Function('c')(x); T=tanh(x)
A=lambda f:diff(f,x)+T*f; Ad=lambda f:-diff(f,x)+T*f
S=lambda e:simplify(e.rewrite(exp))
assert S(expand(Ad(A(c))-(-diff(c,x,2)-2*sech(x)**2*c+c)))==0; print("A^dagger A = -d^2-2sech^2+1: ok")
assert S(A(sech(x)))==0 and S(-diff(sech(x),x,2)-2*sech(x)**3+sech(x))==0; print("A sech=0; H sech=-sech: ok")
g=sinh(x)+x*sech(x); assert S(-diff(g,x,2)-2*sech(x)**2*g+g)==0; assert S(A(g)-2*cosh(x))==0; print("second epsilon=-1 solution sinh+x sech: ok, A of it = 2cosh x (not zero, not normalisable)")
assert S(diff(sech(x)**2,x,2)-(4*sech(x)**2-6*sech(x)**4))==0
F=lambdify(x,sech(x)**2/2); t=np.linspace(-30,30,60001); print("norm of sech/sqrt2:",np.trapz(F(t),t))
f=(1+x+I*x**2)*exp(-x**2/2)
G=lambdify(x,conjugate(f)*Ad(A(f)),'numpy');H=lambdify(x,A(f)*conjugate(A(f)),'numpy'); u=np.linspace(-12,12,24001)
a,b=np.trapz(G(u),u),np.trapz(H(u),u); print("parts identity:",a,b); assert abs(a-b)<1e-8
L=15;n=6000;h=2*L/n;s=-L+h*np.arange(1,n); w=eigh_tridiagonal(2/h**2-2/np.cosh(s)**2,-np.ones(n-2)/h**2,select='i',select_range=(0,1),eigvals_only=True)
print("lowest eps in box |x|<15:",w); assert abs(w[0]+1)<1e-3 and w[1]>0
