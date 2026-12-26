from sympy import *
x=symbols('x')
def run(w,a,b,N=5):
    ip=lambda f,g: integrate(expand(f*g)*w,(x,a,b))
    p=[Integer(1)]; al=[]; be=[None]
    al.append(ip(x,1)/ip(1,1)); p.append(x-al[0])
    for n in range(2,N+1):
        an=ip(x*p[-1],p[-1])/ip(p[-1],p[-1]); bn2=ip(p[-1],p[-1])/ip(p[-2],p[-2])
        al.append(an); be.append(sqrt(bn2)); p.append(expand((x-an)*p[-1]-bn2*p[-2]))
        assert all(simplify(ip(p[n],p[j]))==0 for j in range(n))
        M=Matrix(n,n,lambda i,j: al[i] if i==j else (be[max(i,j)] if abs(i-j)==1 else 0))
        assert expand((x*eye(n)-M).det(method='berkowitz')-p[n])==0
        P=Poly(p[n],x); assert P.is_sqf and P.count_roots(a,b)==n and P.eval(a)!=0
        if b!=oo: assert P.eval(b)!=0
run(Integer(1),Integer(-1),Integer(1)); run(1+x,Integer(0),Integer(2)); run(exp(-x),Integer(0),oo)
print("PASS: orthogonality, det identity, n distinct roots in (a,b) for 3 weights, n=2..5")
