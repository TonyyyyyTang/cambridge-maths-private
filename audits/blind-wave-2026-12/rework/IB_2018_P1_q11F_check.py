import numpy as np, sympy as sp
# (c) operator norm of Df-I versus |2z-1|, from the Jacobian of f itself
x,y=sp.symbols('x y',real=True)
A=sp.Matrix([x**2-y**2,2*x*y]).jacobian([x,y])-sp.eye(2)
assert sp.simplify(A.T*A-((2*x-1)**2+4*y**2)*sp.eye(2))==sp.zeros(2)
F=sp.lambdify((x,y),A); rng=np.random.default_rng(1); inside=0
for p in rng.uniform([-1,-1],[2,1],(4000,2)):
    n=np.linalg.norm(np.array(F(*p),float),2)<1
    d=(p[0]-.5)**2+p[1]**2<.25
    assert n==d; inside+=d
print('(c) norm<1 iff in disc centre (1/2,0), radius 1/2; points inside:',inside)
# (b) counterexample h(t)=t+sqrt(1+t^2): |h'-1|<1, image (0,oo)
t=sp.symbols('t',real=True); s=sp.symbols('s',positive=True)
h=t+sp.sqrt(1+t**2)
assert sp.simplify(1-(sp.diff(h,t)-1)**2-1/(1+t**2))==0
assert sp.limit(h,t,-sp.oo)==0 and sp.limit(h,t,sp.oo)==sp.oo
assert sp.expand((s-(s-1/s)/2)**2-(1+((s-1/s)/2)**2))==0  # sqrt(1+t^2)=s-t>0 at t=(s-1/s)/2
assert all(abs(float(h.subs(t,(q-1/q)/2))-q)<1e-9 for q in (.01,.5,1.,7.,90.))
print('(b) 1-(h\'-1)^2 = 1/(1+t^2) > 0; every s>0 attained, limit 0 at -oo')
# (b) injectivity estimate |f(p)-f(q)|>0 on disc for z^2
z=.5+.5*np.sqrt(rng.random(3000))*np.exp(2j*np.pi*rng.random(3000)); w=np.roll(z,1)
assert (abs((z**2-z)-(w**2-w))<abs(z-w)).all(); print('(b) |g(p)-g(q)|<|p-q| on the disc: ok')
