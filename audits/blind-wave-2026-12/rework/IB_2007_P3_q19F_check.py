"""Gram-Schmidt (no recurrence used) and then test the recurrence with the claimed a_n, b_n, exactly."""
import sympy as sp
x=sp.symbols('x')
for w,a,b in [(sp.Integer(1),-1,1),(1+x,0,2),(sp.exp(-x),0,sp.oo),(1+x**2+x**3,0,1)]:
    ip=lambda p,q:sp.integrate(sp.expand(p*q)*w,(x,a,b))
    Q=[]
    for n in range(6): Q.append(sp.expand(x**n-sum(ip(x**n,q)/ip(q,q)*q for q in Q)))
    bs=[]
    for n in range(5):
        an=ip(x*Q[n],Q[n])/ip(Q[n],Q[n]); bn=ip(Q[n],Q[n])/ip(Q[n-1],Q[n-1]) if n else 0
        assert sp.simplify(sp.expand(Q[n+1]-(x-an)*Q[n]+(bn*Q[n-1] if n else 0)))==0
        if n: assert bn>0; bs.append(sp.simplify(bn))
    print("w =",w,"on",(a,b),"b_1..b_4 =",bs)
