from mpmath import mp, quad, mpf
import itertools
mp.dps=20
for (n,k,S,al) in itertools.product((1,3),(2,5),(0,1,2),(1.5,2,4)):
    N=n*k; al=mpf(al)
    def mean(prior):
        f=lambda t:t**S*(1-t)**(N-S)*prior(t)
        return quad(lambda t:t*f(t),[0,.5,1])/quad(f,[0,.5,1])
    m1=mean(lambda t:al*t**(al-1)); m2=mean(lambda t:al*(1-t)**(al-1))
    assert abs(m1-(S+al)/(N+al+1))<1e-10 and abs(m2-(S+1)/(N+al+1))<1e-10 and m2<m1
    c=N/(N+al+1); assert abs(m1-(c*mpf(S)/N+(1-c)*al/(al+1)))<1e-10
    assert abs(m2-(c*mpf(S)/N+(1-c)/(al+1)))<1e-10
for S in range(0,7):
    N=6; A=[1+j*.5 for j in range(1,400)]
    a=[(S+x)/(N+x+1) for x in A]; b=[(S+1)/(N+x+1) for x in A]
    assert all(u<v for u,v in zip(a,a[1:])) and all(u>v for u,v in zip(b,b[1:]))
print("posterior means (by quadrature), decompositions, ordering, monotonicity in alpha: ok")
