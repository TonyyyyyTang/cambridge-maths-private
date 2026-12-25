from math import comb,pi,sqrt
from fractions import Fraction as F
import sympy as sp
for k in(10,1000,100000):
    a=1.0
    for j in range(1,k+1): a*=(2*j-1)/(2*j)
    print(k,"sqrt(k)4^-k C(2k,k)=",sqrt(k)*a)
print("1/sqrt(pi)=",1/sqrt(pi),"  sqrt(pi)=",sqrt(pi))
# first-return law by exact path counting (walk killed at 0), against series of 1-sqrt(1-s^2)
N=24; dist={1:F(1,2),-1:F(1,2)}; f=[F(0)]*(N+1)
for n in range(2,N+1):
    new={}
    for i,p in dist.items():
        for j in(i-1,i+1): new[j]=new.get(j,0)+p/2
    f[n]=new.pop(0,F(0)); dist=new
s=sp.symbols('s')
ser=sp.Poly(sp.series(1-sp.sqrt(1-s**2),s,0,N+1).removeO(),s)
assert all(sp.Rational(f[n].numerator,f[n].denominator)==ser.coeff_monomial(s**n) for n in range(N+1))
print("first-return probabilities f_2..f_8:",[str(f[n]) for n in(2,4,6,8)],"match 1-sqrt(1-s^2) up to s^%d"%N)
# truncated means grow
m=0;t=0.5;out=[]
for k in range(1,10**6+1):
    m+=2*k*t
    t*=(2*k-1)/(2*k+2)
    if k in(100,10**4,10**6): out.append(m)
print("truncated E[T;T<=2K], K=1e2,1e4,1e6:",out,"diverging like sqrt(K)")
