import sympy as sp, mpmath as mp
mp.mp.dps=60; X=sp.symbols('x')
for n in range(0,13):   # leading coeff and coefficient of x^n in T_{n+1}
    P=sp.Poly(sp.chebyshevt(n+1,X),X); assert P.LC()==2**n and P.coeff_monomial(X**n)==0
print("T_{n+1}: coeff of x^{n+1} is 2^n; coeff of x^n is 0")
cheb=lambda n:[mp.cos((i+mp.mpf(1)/2)*mp.pi/(n+1)) for i in range(n+1)]
equi=lambda n:[-1+(i+mp.mpf(1)/2)*2/(n+1) for i in range(n+1)]
Pi=lambda x,X:mp.fprod(x-a for a in X)
grid=[mp.mpf(j)/150-1 for j in range(301)]
for n in (0,1,2,5,12,25):
    m=max(abs(Pi(x,cheb(n))) for x in grid)*2**n; assert m<=1+mp.mpf(10)**-40 and abs(m-1)<1e-30
print("max|Pi|*2^n = 1 for Chebyshev points")
def interp(f,X,x):
    s=mp.mpf(0)
    for i,a in enumerate(X):
        s+=f(a)*mp.fprod((x-b)/(a-b) for j,b in enumerate(X) if j!=i)
    return s
k=mp.mpf(10); f=lambda x:mp.cos(k*x)
for n in (5,10,20,30):
    Xn=cheb(n); e=max(abs(f(x)-interp(f,Xn,x)) for x in grid[::10]); b=k**(n+1)/mp.factorial(n+1)/2**n
    print("n",n,"error",mp.nstr(e,3),"bound",mp.nstr(b,3)); assert e<=b
assert e<1e-9
for n in range(1,201):
    v=Pi(mp.mpf(1),equi(n)); assert v>(2/mp.e)**n
    assert mp.fsum(mp.log(j+mp.mpf(1)/2) for j in range(1,n+1))>(n+1)*mp.log(n+1)-n
print("Pi(1)>(2/e)^n for 1<=n<=200; n=0 gives Pi(1) =",Pi(mp.mpf(1),equi(0)),"(equality); ratio at n=200:",mp.nstr(v/(2/mp.e)**200,6),"(limit 2 sqrt2/e =",mp.nstr(2*mp.sqrt(2)/mp.e,6),")")
