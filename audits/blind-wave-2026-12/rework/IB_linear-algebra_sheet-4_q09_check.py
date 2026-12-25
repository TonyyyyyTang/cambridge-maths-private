from sympy import *
t=symbols('t'); n=6
ip=lambda f,g: integrate(expand(f*g),(t,-1,1))
al=lambda f: expand((1-t**2)*diff(f,t,2)-2*t*diff(f,t))
M=[t**i for i in range(n+1)]
assert all(ip(al(f),g)==ip(f,al(g)) for f in M for g in M)
A=Matrix(n+1,n+1,lambda i,j: Poly(al(M[j]),t).coeff_monomial(t**i)); 
assert A.is_upper; ev=A.eigenvects(); print('eigenvalues',sorted((e[0] for e in ev),reverse=True)); assert all(len(e[2])==1 for e in ev)
assert Matrix(n+1,n+1,lambda i,j: ip(M[i],M[j])).is_positive_definite
s=[expand(diff((1-t**2)**k,t,k)) for k in range(n+1)]
u=[]
for k in range(n+1):
    assert degree(s[k],t)==k if k else s[0]==1
    assert LC(Poly(s[k],t))==(-1)**k*factorial(2*k)/factorial(k)
    assert all(ip(s[k],M[i])==0 for i in range(k)); assert expand(al(s[k])+k*(k+1)*s[k])==0
    assert ip(s[k],s[k])==Rational(2**(2*k+1)*factorial(k)**2,2*k+1)
    v=M[k]-sum((ip(M[k],w)*w/ip(w,w) for w in u),S(0)); v=expand(v); u.append(v)
    assert expand(v-(-1)**k*factorial(k)/factorial(2*k)*s[k])==0
    e=v/sqrt(ip(v,v)); assert simplify(e-(-1)**k*sqrt(Rational(2*k+1,2))/(2**k*factorial(k))*s[k])==0
    assert expand(s[k]-(-1)**k*2**k*factorial(k)*legendre(k,t))==0
print('ALL PASSED for n=6')
