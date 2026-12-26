import sympy as sp, mpmath as mp
t,s,u=sp.symbols('t s u',positive=True); a=sp.symbols('a',positive=True)
for n in range(6):
    assert sp.simplify(sp.integrate(sp.exp(-s*t)*t**n,(t,0,sp.oo))-sp.factorial(n)/s**(n+1))==0
    # s -> s+a gives L{e^{-at}t^n}
    assert sp.simplify(sp.integrate(sp.exp(-(s+a)*t)*t**n,(t,0,sp.oo))-sp.factorial(n)/(s+a)**(n+1))==0
f=t-2+(t+2)*sp.exp(-t)
assert sp.simplify(sp.integrate(sp.expand(f*sp.exp(-s*t)),(t,0,sp.oo))-1/(s**2*(s+1)**2))==0
assert sp.simplify(sp.integrate((t-u)*u*sp.exp(-u),(u,0,t))-f)==0
assert sp.simplify(f.diff(t,4)+2*f.diff(t,3)+f.diff(t,2))==0
assert [sp.simplify(f.diff(t,k).subs(t,0)) for k in range(4)]==[0,0,0,1]
# numerical Bromwich integral, c=1
for T in (0.7,3.0):
    v=mp.quad(lambda y:mp.re(mp.exp((1+1j*y)*T)/((1+1j*y)**2*(2+1j*y)**2)),mp.linspace(0,200,201))/mp.pi
    print(T,v,sp.N(f.subs(t,T))); assert abs(v-float(f.subs(t,T)))<1e-6
print("OK")
