from fractions import Fraction as Fr
from math import lcm,gcd,ceil
import random, sympy as sp
def rnd(P,m):
    q=[lcm(*[p.denominator for p in r]) for r in P]
    n=[-(-a//b)*b for a,b in zip(m,q)]
    out=[sum(P[i][j]*n[i] for i in range(len(P))) for j in range(len(P))]
    assert all(o.denominator==1 for o in out); return n,[int(o) for o in out]
t=Fr(1,3);P=[[t,t,t],[0*t,t,2*t],[2*t,0*t,t]];m=[3,3,3]
for r in range(1,6):
    n,m2=rnd(P,m);print('round',r,'have',m,'topped up',n,'after passing',m2);m=m2
assert m==[6,3,6]
def pi(P):
    n=len(P);v=sp.Matrix([[sp.Rational(x.numerator,x.denominator) for x in r] for r in P])
    ns=(v.T-sp.eye(n)).nullspace();assert len(ns)==1
    s=ns[0]/sum(ns[0]);return [Fr(int(x.p),int(x.q)) for x in s]
random.seed(2);worst=0;c=0
while c<200:
    n=random.randint(2,4);P=[]
    for i in range(n):
        r=[random.choice([0,0,1,1,2,3]) for _ in range(n)]
        r[(i+1)%n]+=1                     # cycle => irreducible
        if i==0: r[0]+=1                  # self-loop => aperiodic
        s=sum(r);P.append([Fr(x,s) for x in r])
    p=pi(P);m=[random.randint(0,12) for _ in range(n)]
    if not any(m): continue
    k=0
    while True:
        nn,m2=rnd(P,m);k+=1
        if m2==m and nn==m: break
        m=m2;assert k<10**5
    assert [Fr(x,sum(m)) for x in m]==p;worst=max(worst,k);c+=1
print('200 random aperiodic chains end at a multiple of pi; most rounds',worst)
h=Fr(1,2);P=[[0*h,h,h],[2*h,0*h,0*h],[2*h,0*h,0*h]];m=[2,2,2];s=[]
for _ in range(6): n,m2=rnd(P,m);assert n==m;s.append(m);m=m2
print('periodic chain, equal starts:',s)
