import sympy as sp, numpy as np
w,z=sp.symbols('w z'); R=sp.Rational
def solve(s):   # solve the order conditions directly, no use of the formula
    r=sp.symbols('r0:%d'%s); sg=sp.symbols('sg'); co=list(r)+[1]
    eqs=[sum(co[l]*sp.Integer(l)**q for l in range(s+1))-(q*sp.Integer(s)**(q-1)*sg if q else 0) for q in range(s+1)]
    sol=sp.solve(eqs,list(r)+[sg],dict=True); assert len(sol)==1
    return sp.expand(sum(co[l]*w**l for l in range(s+1)).subs(sol[0])),sol[0][sg]
for s in range(1,8):
    rho,sg=solve(s); H=1/sum(R(1,l) for l in range(1,s+1))
    assert sg==H and sp.expand(rho-H*sum(R(1,l)*w**(s-l)*(w-1)**l for l in range(1,s+1)))==0
    if s in(2,3): print(s,rho,sg,sp.factor(rho),[abs(complex(q)) for q in sp.roots(rho,w)])
th=sp.symbols('th',real=True)
Z=R(3,2)-2*sp.exp(-sp.I*th)+sp.exp(-2*sp.I*th)/2
rr,ii=Z.rewrite(sp.cos).expand().as_real_imag()
assert sp.simplify(sp.expand_trig(rr-(1-sp.cos(th))**2))==0
assert sp.simplify(sp.expand_trig(ii-sp.sin(th)*(2-sp.cos(th))))==0
rng=np.random.default_rng(0); m=0
for _ in range(40000):
    q=-10**rng.uniform(-3,3)+1j*rng.normal()*10**rng.uniform(-3,3)
    m=max(m,abs(np.roots([1-2*q/3,-4/3,1/3])).max())
print("max |root| over sampled left half-plane:",m); assert m<1
# convergence order on y'=-y+cos t+sin t... exact y=sin t
for s,co,sg in((2,[1/3,-4/3],2/3),(3,[-2/11,9/11,-18/11],6/11)):
    e=[]
    for N in(100,200,400):
        h=2/N; y=[np.sin(k*h) for k in range(s)]
        for n in range(N-s+1):
            T=(n+s)*h; rhs=-sum(co[l]*y[n+l] for l in range(s))+h*sg*(np.cos(T)+np.sin(T)); y.append(rhs/(1+h*sg))
        e.append(abs(y[-1]-np.sin(2)))
    o=np.log2(e[1]/e[2]); print("observed order",s,o); assert abs(o-s)<0.1
print("OK")
