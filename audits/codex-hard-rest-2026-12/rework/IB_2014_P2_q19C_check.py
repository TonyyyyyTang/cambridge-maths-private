import sympy as sp
x,t,c0,c1,c3=sp.symbols('x t c0 c1 c3'); R=sp.Rational
sol=sp.solve([sp.diff(x**p,x,2).subs(x,2)-c0*0**p-c1-c3*3**p for p in range(3)],[c0,c1,c3]); print(sol)
assert (sol[c0],sol[c1],sol[c3])==(R(2,3),-1,R(1,3))
lam=lambda f: sp.diff(f,x,2).subs(x,2)-R(2,3)*f.subs(x,0)+f.subs(x,1)-R(1,3)*f.subs(x,3)
K=[(2*t**2/3,0,1),(2-(3-t)**2/3,1,2),(-(3-t)**2/3,2,3)]
for f in (x**3,x**5,sp.exp(x),sp.sin(2*x),1/(1+x)):
    d=sp.diff(f,x,3).subs(x,t)
    v=sum(sp.Integral(k*d,(t,a,b)).evalf(20) for k,a,b in K)/2
    assert abs(sp.N(lam(f),20)-v)<1e-14; print(f,sp.N(lam(f),10),sp.N(v,10))
s=sum(abs(sp.integrate(k,(t,a,b))) for k,a,b in K)/2
r=max(abs(k.subs(t,q)) for k,a,b in K for q in (a,b))/2
print("r=",r,"s=",s,"lambda(x^3)=",lam(x**3)); assert (r,s,lam(x**3))==(R(5,6),R(7,9),4)
# sharpness, directly from lambda (not from K). f'''=triangular bump of unit mass on [2-e,2]; f'''= +1 then ramp to -1 after 2
def third(pieces):          # triple integral from 0 of piecewise f''', returns f''(2)-... 
    F=lambda p: sum(sp.integrate((p-t)**2/2*g,(t,a,min(b,p))) for g,a,b in pieces if a<p)
    f2=sum(sp.integrate(g,(t,a,min(b,2))) for g,a,b in pieces if a<2)
    return f2-R(2,3)*F(0)+F(1)-R(1,3)*F(3)
for e in (R(1,10),R(1,1000)):
    l1=third([(4*(t-2+e)/e**2,2-e,2-e/2),(4*(2-t)/e**2,2-e/2,2)])
    l2=third([(sp.Integer(1),0,2),(1-2*(t-2)/e,2,2+e),(sp.Integer(-1),2+e,3)])
    print("eps",e,"ratio L1",sp.N(l1),"<5/6=.8333; ratio Linf",sp.N(l2),"<7/9=.7778"); assert l1<r and l2<s
assert r-l1<R(1,1000) and s-l2<R(1,1000)
print("x^3: 4 <= r*18 =",r*18,", 4 <= s*6 =",s*6)
