from sympy import *
t,s=symbols('t s',real=True); h=symbols('hbar',positive=True)
H3=diag(-1,1); H1=Matrix([[0,1],[1,0]]); H2=Matrix([[0,I],[-I,0]])  # columns = images of chi0, chi1
c0,c1=Matrix([1,0]),Matrix([0,1])
assert H1*c0==c1 and H1*c1==c0 and H2*c0==-I*c1 and H2*c1==I*c0 and H2.H==H2
a=Matrix([cos(t/h),-I*sin(t/h)])
assert simplify(I*h*diff(a,t)-H1*a)==zeros(2,1) and a.subs(t,0)==c0
T=pi*h/2
assert a.subs(t,T)==-I*c1 and H3*a.subs(t,T)==a.subs(t,T)
assert solveset(cos(s),s,Interval.Lopen(0,pi/2))==FiniteSet(pi/2)   # smallest positive zero
b=Matrix([-I*sin(s/h),-I*cos(s/h)])
assert simplify(I*h*diff(b,s)-H2*b)==zeros(2,1) and b.subs(s,0)==a.subs(t,T)
assert b.subs(s,T)==-I*c0
import numpy as np
from scipy.linalg import expm
n=lambda M:np.array(M.tolist(),complex)
fin=expm(-1j*n(H2)*np.pi/2)@expm(-1j*n(H1)*np.pi/2)@np.array([1,0])
assert np.allclose(fin,[-1j,0])
rng=np.random.default_rng(1)
for _ in range(20):
    v=rng.normal(size=2)+1j*rng.normal(size=2); v/=np.linalg.norm(v)
    assert abs(abs(np.vdot(v,fin))**2-abs(v[0])**2)<1e-12
print("PASS a0=cos(t/hbar), a1=-i sin(t/hbar), T=pi hbar/2, final state -i chi0")
