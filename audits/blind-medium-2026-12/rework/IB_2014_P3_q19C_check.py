import sympy as sp, numpy as np
h,a,z=sp.symbols('h a z')
f0,f1,f2=sp.symbols('f0 f1 f2')
# generic scalar f about y_n: f(y_n+d)=f0+f1 d+f2 d^2/2+O(d^3); solve implicit k2 by iteration
F=lambda d:f0+f1*d+f2*d**2/2
tr=lambda e:sum(sp.expand(e).coeff(h,i)*h**i for i in range(4))
k1=h*f0;k2=k1
for _ in range(5): k2=tr(h*F((1-a)*k1+a*k2))
num=tr((k1+k2)/2)
exact=h*f0+h**2/2*f1*f0+h**3/6*(f2*f0**2+f1**2*f0)
err=sp.factor(sp.expand(exact-num)); print('local error',err)
assert sp.expand(err-h**3*((sp.Rational(1,6)-a/2)*f1**2*f0-f2*f0**2/12))==0
# stability function from scheme itself
K=sp.symbols('K'); s=sp.solve(K-z*(1+(1-a)*z+a*K),K)[0]
R=sp.factor(1+(z+s)/2); print('R =',R)
assert sp.simplify(R-(2+(2-2*a)*z+(1-2*a)*z**2)/(2*(1-a*z)))==0
Rf=sp.lambdify((z,a),R)
# numeric search for A-stability on left half plane
pts=np.concatenate([-10.0**np.random.uniform(-3,6,40000)*np.exp(1j*np.random.uniform(-1.57,1.57,40000))])
for av in [-3,-.5,0.,.2,.4,.49,.5,.51,.6,1.,2.,10.]:
    print(av,'max|R| over Re z<0 sample:',np.abs(Rf(pts,av)).max())
    assert (np.abs(Rf(pts,av)).max()<1)==(av==.5)
q=np.random.normal(size=50000)*5+1j*np.random.normal(size=50000)*5
assert np.all((np.abs(Rf(q,.5))<1)==(q.real<0)); print('a=1/2: |R|<1 iff Re z<0 on 50000 points')
# observed global order for y'=1+y^2 , y(0)=0, t=1
def run(av,N):
    H=1/N;y=0.
    for _ in range(N):
        k=H*(1+y*y);l=k
        for _ in range(60): l=H*(1+(y+(1-av)*k+av*l)**2)
        y+=(k+l)/2
    return abs(y-np.tan(1))
for av in [0,1/4,1/3,.5,1]: print('a',round(av,3),'observed order',np.log2(run(av,400)/run(av,800)))
