import sympy as sp
x,t=sp.symbols('x t',real=True); N=7
T=[sp.expand(sp.chebyshevt(n,x)) for n in range(N)]; U=[sp.diff(p,x) for p in T]
w=sp.sqrt(1-x**2)
for n in range(N):
    y,u=T[n],U[n]
    assert sp.expand((1-x**2)*sp.diff(y,x,2)-x*sp.diff(y,x)+n**2*y)==0
    assert sp.simplify(sp.diff(w*sp.diff(y,x),x)+n**2*y/w)==0
    assert sp.expand((1-x**2)*sp.diff(u,x,2)-3*x*sp.diff(u,x)+(n**2-1)*u)==0
    assert sp.simplify(sp.diff(w**3*sp.diff(u,x),x)+(n**2-1)*w*u)==0
# integrals with x=cos t: dx/sqrt -> dt ; sqrt dx -> sin^2 t dt
def I(p,extra): return sp.integrate(sp.expand(sp.expand(p.subs(x,sp.cos(t))*extra).rewrite(sp.exp)),(t,0,sp.pi))
for n in range(N):
    for m in range(n+1):
        a=sp.simplify(I(T[n]*T[m],1)); b=sp.simplify(I(U[n]*U[m],sp.sin(t)**2))
        if n!=m: assert a==0 and b==0,(n,m,a,b)
        else: 
            assert a==(sp.pi if n==0 else sp.pi/2) and b==n**2*sp.pi/2,(n,a,b)
print("ODEs, Sturm-Liouville forms, orthogonality and norms verified for 0<=m,n<=6: PASS")
