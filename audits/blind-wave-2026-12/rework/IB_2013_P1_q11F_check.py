import numpy as np, sympy as sp
t=np.linspace(-3,3,20001)
for n in (4,100,2500):
    assert abs(np.sin(n*t)/np.sqrt(n)).max()<=n**-.5
# at every x, one of |cos nx|,|cos 2nx| is >= 1/2
u=np.linspace(0,2*np.pi,400001); m=np.maximum(abs(np.cos(u)),abs(np.cos(2*u))).min()
print('min over x of max(|cos nx|,|cos 2nx|) = %.6f'%m); assert m>=.5-1e-9
# term derivative and bound
x,n=sp.symbols('x n',positive=True)
un=x**n*sp.sin(n*x)/(n**3+1); d=(n*x**(n-1)*sp.sin(n*x)+n*x**n*sp.cos(n*x))/(n**3+1)
assert sp.simplify(un.diff(x)-d)==0; print('term derivative verified')
X=np.linspace(-1,1,40001)
def U(k,X): return X**k*np.sin(k*X)/(k**3+1)
def D(k,X): return (k*X**(k-1)*np.sin(k*X)+k*X**k*np.cos(k*X))/(k**3+1)
for k in range(1,200):
    assert abs(D(k,X)).max()<=2*k/(k**3+1)+1e-15<=2/k**2+1e-14
print("|u_n'| <= 2n/(n^3+1) <= 2/n^2 on [-1,1]")
P=np.array([-.95,-.4,0.,.3,.77,.99]); h=1e-5; N=3000
S=lambda z:sum(U(k,z) for k in range(1,N)); q=(S(P+h)-S(P-h))/(2*h); s=sum(D(k,P) for k in range(1,N))
print('max |difference quotient - termwise derivative| = %.1e'%abs(q-s).max()); assert abs(q-s).max()<1e-6
print('ALL OK')
