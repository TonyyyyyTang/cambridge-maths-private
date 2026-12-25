from sympy import *
from itertools import permutations
# exact: for theta=1 test E[3X1^2 phi(T)] = E[est phi(T)] by integrating over every ordering of the cube
def E(fun,n):
    xs=symbols('x1:%d'%(n+1)); tot=0
    for p in permutations(range(n)):
        o=[xs[i] for i in p]; e=expand(fun(xs,o[0],o[-1]))
        for i,v in enumerate(o): e=expand(integrate(e,(v,-1,o[i+1] if i+1<n else 1)))
        tot+=e
    return tot/2**n
est=lambda a,b,n:((n+1)*(a**2+b**2)+(n-2)*a*b)/n
for n in(2,3,4):
    for i in range(3):
        for j in range(3):
            assert E(lambda x,a,b:(3*x[0]**2-est(a,b,n))*a**i*b**j,n)==0
a,b=symbols('a b')
for n in range(2,9):
    d=lambda f:integrate(integrate(expand(f*n*(n-1)*(b-a)**(n-2)/2**n),(a,-1,b)),(b,-1,1))
    m1=d(est(a,b,n)); V=d(est(a,b,n)**2)-m1**2
    assert m1==1 and V<Rational(4,5) and V>Rational(4,n*(n+4))
    print("n",n,"Var/theta^2 =",V,"< 4/5; (n+2)/n max|X|^2 has",Rational(4,n*(n+4)))
print("19E: conditional-expectation identity exact for n=2,3,4; unbiased, smaller variance n=2..8")
