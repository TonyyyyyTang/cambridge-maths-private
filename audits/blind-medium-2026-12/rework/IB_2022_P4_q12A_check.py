import sympy as sp, mpmath as mp
t,s,u=sp.symbols('t s u',positive=True)
f=((t-1)+(t+1)*sp.exp(-2*t))/4
F=1/(s**2*(s+2)**2)
for n in range(5):
    assert sp.simplify(sp.integrate(sp.exp(-s*t)*t**n,(t,0,sp.oo))-sp.factorial(n)/s**(n+1))==0
print('t^n transform, n=0..4: ok')
assert sp.simplify(sp.integrate(sp.expand(sp.exp(-s*t)*f),(t,0,sp.oo))-F)==0
print('forward transform of f equals F: ok')
assert sp.simplify(sp.integrate((t-u)*u*sp.exp(-2*u),(u,0,t))-f)==0
print('convolution: ok')
D=lambda k: sp.diff(f,t,k)
assert sp.simplify(D(4)+4*D(3)+4*D(2))==0
assert [sp.simplify(D(k).subs(t,0)) for k in range(4)]==[0,0,0,1]
print('ODE and initial data: ok')
# Bromwich line integral, gamma=1, done numerically
mp.mp.dps=15
for T in (0.7,2.0,-1.0):
    g=lambda y:(mp.exp((1+1j*y)*T)/((1+1j*y)**2*(3+1j*y)**2)).real/mp.pi
    v=mp.quad(g,mp.linspace(0,200,201))
    e=float(f.subs(t,T)) if T>0 else 0.0
    print('Bromwich T=',T,mp.nstr(v,9),'expected',round(e,9)); assert abs(v-e)<1e-6
