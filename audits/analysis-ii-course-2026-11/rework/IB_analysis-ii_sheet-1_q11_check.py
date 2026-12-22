from mpmath import mp, mpf, sqrt, sin, pi
import random
mp.dps=40; random.seed(11)
# (i)
for n in [1,10,10**3,10**6,10**9]:
    a,b=sqrt(2*pi*n),sqrt(2*pi*n+pi/2)
    assert abs(b-a-(pi/2)/(a+b))<mpf(10)**-25 and b-a<=pi/(4*a)
    assert abs(sin(b**2)-sin(a**2)-1)<mpf(10)**-20
# (ii) for both conventions of N
def f(x,s):
    m=int(sqrt(x)); return min(abs(x-n*n) for n in range(max(s,m-1),m+3))
for s in (0,1):
    for n in range(1,300): assert f(mpf(n*n+n),s)==n
    for _ in range(5000):
        x,y=mpf(random.uniform(0,2000)),mpf(random.uniform(0,2000))
        assert abs(f(x,s)-f(y,s))<=abs(x-y)+mpf(10)**-30
assert f(mpf(0),0)==0 and f(mpf(0),1)==1
# (iii) bound, decay, and the derivative really is unbounded (so MVT alone would not do)
g=lambda x:sin(x**3)/(x+1)
for _ in range(5000):
    x=mpf(random.uniform(0,1e4)); assert abs(g(x))<=1/(x+1)<=1
dg=lambda x:3*x**2*mp.cos(x**3)/(x+1)-sin(x**3)/(x+1)**2
assert dg((2*pi*10**9)**(mpf(1)/3))>1000
print("PASS: (i) witness sequences, (ii) 1-Lipschitz and f(n^2+n)=n, (iii) |f|<=1/(x+1)")
