import numpy as np, math
from fractions import Fraction as Fr
F=math.factorial
def p(n): return Fr(sum((F(n)//(F(i)*F(j)*F(n-i-j)))**2 for i in range(n+1) for j in range(n+1-i))*math.comb(2*n,n),6**(2*n))
# direct simulation of the exact law on a grid, independent of the formula
N=16; S=2*N+3; a=np.zeros((S,)*3); o=N+1; a[o,o,o]=1
for t in range(1,2*N//2+1):
    a=sum(np.roll(a,s,ax) for ax in range(3) for s in(1,-1))/6
    if t%2==0: assert abs(a[o,o,o]-float(p(t//2)))<1e-14
    else: assert a[o,o,o]==0
for m in range(1,14):
    n=3*m; mx=max(F(n)//(F(i)*F(j)*F(n-i-j)) for i in range(n+1) for j in range(n+1-i))
    assert mx==F(n)//F(m)**3
    assert p(n)<=Fr(math.comb(2*n,n)*mx,4**n*3**n)
    assert p(n)>=p(n-1)/36 and p(n)>=p(n-2)/1296
n=39; b=math.comb(2*n,n)/4**n*F(n)/F(13)**3/3**n
print('bound*n^1.5 at n=39',b*n**1.5,'limit',1.5*3**.5/math.pi**1.5)
P=[float(p(n)) for n in range(61)]; tail=2*(3/(4*math.pi))**1.5*2/math.sqrt(60.5)
G=sum(P)+tail; print('sum p_2n ~',G,' return prob ~',1-1/G); assert abs(G-1.516386)<2e-3
