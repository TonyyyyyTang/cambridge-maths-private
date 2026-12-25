"""Solve the absorption equations of each strategy's chain directly, compare with the closed forms."""
import sympy as sp
from fractions import Fraction
import random
p=sp.symbols('p',positive=True); q=1-p
def solve(bet):
    h=sp.symbols('h0:9')
    eq=[h[0],h[8]-1]+[h[i]-p*h[i+bet(i)]-q*h[i-bet(i)] for i in range(1,8)]
    return sp.solve(eq,h,dict=True)[0][h[3]]
bold=lambda i:min(i,8-i)
A=solve(lambda i:1); B=solve(bold); D=solve(lambda i:1 if i==3 else bold(i))
r=q/p
assert sp.simplify(A-(r**3-1)/(r**8-1))==0
assert sp.simplify(B-(p**2+p*q*p))==0
assert sp.simplify(D-B)==0
P=sp.Rational(2,5)
print("p=2/5: timid",sp.nsimplify(A.subs(p,P)),float(A.subs(p,P)),"bold",B.subs(p,P),"modified",sp.simplify(D).subs(p,P))
# polynomial used in the general comparison
s=sp.symbols('s')
diff=sp.expand((1+2*s)*(1+s**2)*(1+s**4)-(s**2+s+1)*(1+s)**2)
assert sp.expand(diff-s*(2*s**6+s**5+2*s**4-s**2-3*s-1))==0
assert sp.count_roots(sp.Poly(sp.cancel(diff/s/(s-1)),s),1,None)==0
for k in range(1,500):
    x=sp.Rational(k,1000); a=((1-x)/x); assert x*x*(2-x)>(a**3-1)/(a**8-1)
# optimality of 3/8-type value: best achievable from 3 by value iteration at p=2/5
V=[0.]*8+[1.]
for _ in range(3000):
    V=[0.]+[max(.4*V[i+b]+.6*V[i-b] for b in range(1,min(i,8-i)+1)) for i in range(1,8)]+[1.]
print("optimal value from 3 at p=2/5 (integer stakes):",V[3])
random.seed(1);N=200000;w=0
for _ in range(N):
    x=3
    while 0<x<8:
        b=1 if x==3 else bold(x); x+= b if random.random()<.4 else -b
    w+=x==8
print("simulated modified strategy",w/N); assert abs(w/N-.256)<.005
print("ok")
