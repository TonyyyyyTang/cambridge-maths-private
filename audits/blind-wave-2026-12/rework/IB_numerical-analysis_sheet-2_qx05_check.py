import sympy as sp, numpy as np
a0,a1,a2,b0,b1,b2,w=sp.symbols('a0 a1 a2 b0 b1 b2 w'); a=[a0,a1,a2,1]; b=[b0,b1,b2]
def c(k): return sum(a[m]*sp.Integer(m)**k for m in range(4))-(k*sum(b[m]*sp.Integer(m)**(k-1) for m in range(3)) if k else 0)
s=sp.solve([c(k) for k in range(5)],[a0,a1,b0,b1,b2],dict=True); print('order-4 family:',s)
s=s[0]; assert sp.simplify(s[a0]+a2-8)==0 and s[a1]==-9
s5=sp.solve(c(5).subs(s),a2); print('order>=5 iff a2 in',s5,' c6 there:',c(6).subs(s).subs(a2,s5[0]))
q=w**2+(1+a2)*w+a2-8
rho=w**3+a2*w**2-9*w+8-a2; assert sp.expand((w-1)*q-rho)==0 and sp.expand(q.subs(w,-1))==-8
rng=np.random.default_rng(0); m=9
for z in list(np.linspace(-30,30,6001))+list(rng.uniform(-30,30,20000)+1j*rng.uniform(-30,30,20000)):
    m=min(m,max(abs(np.roots([1,1+z,z-8]))))
print('min over a2 of the largest root modulus of q ~',m,' ; proved lower bound 2sqrt2-1 =',2*2**.5-1); assert m>1.8
# numerical local-error order for y'=-y^2... check on y=e^t with a2=0
v={k:float(x.subs(a2,0)) for k,x in s.items()}
def res(h): return abs(sum([v[a0],v[a1],0,1][j]*np.exp(j*h) for j in range(4))-h*sum([v[b0],v[b1],v[b2]][j]*np.exp(j*h) for j in range(3)))
print('local error ratio h->h/2 (expect ~2^5):',res(.1)/res(.05))
assert abs(res(.1)/res(.05)-32)<4
print('OK')
