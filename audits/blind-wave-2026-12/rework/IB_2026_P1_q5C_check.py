import sympy as sp, numpy as np
z=sp.symbols('z'); h=sp.symbols('h'); Y=sp.symbols('Y',real=True)
def r_of(nu,A,b):
    k=[]
    for i in range(nu): k.append(sp.expand(1+z*sum(A[i][j]*k[j] for j in range(i))))   # k_i=lam*p_i*y
    return sp.expand(1+z*sum(b[i]*k[i] for i in range(nu)))
def gen(nu):
    A=[[sp.Symbol(f'a{i+1}{j+1}') for j in range(i)] for i in range(nu)]
    return A,[sp.Symbol(f'b{i+1}') for i in range(nu)]
for nu in range(1,6):
    A,b=gen(nu); r=r_of(nu,A,b); lead=b[-1]*sp.prod([A[i][i-1] for i in range(1,nu)])
    assert sp.degree(r,z)==nu and sp.expand(sp.Poly(r,z).LC()-lead)==0
print("generic r has degree nu with leading coeff b_nu a_{nu,nu-1}...a_21, nu=1..5")
R=sp.Rational
# order-2 one-parameter family; order-3 two-parameter family from the full nonlinear order conditions
c2,c3=sp.symbols('c2 c3')
assert sp.simplify(r_of(2,[[],[c2]],[1-1/(2*c2),1/(2*c2)])-(1+z+z**2/2))==0
b2,b3=[s for s in [sp.solve([sp.Symbol('b2')*c2+sp.Symbol('b3')*c3-R(1,2),sp.Symbol('b2')*c2**2+sp.Symbol('b3')*c3**2-R(1,3)],[sp.Symbol('b2'),sp.Symbol('b3')])]][0].values()
a32=1/(6*b3*c2)
assert sp.simplify(r_of(3,[[],[c2],[c3-a32,a32]],[1-b2-b3,b2,b3])-(1+z+z**2/2+z**3/6))==0
print("order-2 family and order-3 family give the truncated exponentials")
for nu in(2,3):
    r=sum((sp.I*Y)**l/sp.factorial(l) for l in range(nu+1))
    print("nu",nu,"|r(iY)|^2-1 =",sp.factor(sp.expand(r*sp.conjugate(r))-1))
# direct long integration of y'=i w y (Heun and Kutta-3), step 1
def run(nu,y,N=40000):
    f=lambda u:1j*y*u; u=1+0j
    for _ in range(N):
        k1=f(u)
        if nu==2: k2=f(u+k1); u+=(k1+k2)/2
        else: k2=f(u+k1/2); k3=f(u-k1+2*k2); u+=(k1+4*k2+k3)/6
        if abs(u)>1e6 or abs(u)<1e-6: break
    return abs(u)
g2=[run(2,y) for y in(.3,1,2)]; g3=[run(3,y) for y in(.3,1,1.72,1.74,2.5)]
print("Heun |y_N| at Y=.3,1,2:",g2); print("Kutta3 |y_N| at Y=.3,1,1.72,1.74,2.5:",g3)
assert min(g2)>1 and max(g3[:3])<1 and min(g3[3:])>1
