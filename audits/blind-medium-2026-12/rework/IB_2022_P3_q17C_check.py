import sympy as sp, numpy as np
a,w=sp.symbols('a w')
rho=[-1,-(2*a-3),2*a-3,1];sig=[0,a,a,0]
C=[sp.expand(sum(r*sp.Integer(k)**q for k,r in enumerate(rho))-(q*sum(s*sp.Integer(k)**(q-1) for k,s in enumerate(sig)) if q else 0)) for q in range(6)]
print('C_q =',C,' C_3/3! =',sp.factor(C[3]/6))
assert C[:3]==[0,0,0] and sp.solve(C[3],a)==[6] and C[4].subs(a,6)==0 and C[5].subs(a,6)!=0
assert sp.expand(sum(r*w**k for k,r in enumerate(rho))-(w-1)*(w**2+(2*a-2)*w+1))==0
def rootcond(A):
    r=np.roots([1,2*A-3,3-2*A,-1])
    if max(abs(r))>1+1e-4: return False
    return min(abs(r[i]-r[j]) for i in range(3) for j in range(i))>1e-3
for A in (-1,-.1,.05,.5,1,1.5,1.95,2,2.1,3,6): 
    print(A,rootcond(A),end='; '); assert rootcond(A)==(0<A<2)
print()
# numerical order for y'=-y+cos t (perturbed starting values O(h^3))
def ex(t):return (np.cos(t)+np.sin(t))/2+np.exp(-t)/2
def err(A,N,T=2.):
    h=T/N;t=np.arange(N+1)*h;y=np.zeros(N+1);y[:3]=ex(t[:3])+h**3*np.array([0,1,-1])
    f=lambda i:-y[i]+np.cos(t[i])
    for i in range(N-2): y[i+3]=-(2*A-3)*(y[i+2]-y[i+1])+y[i]+h*A*(f(i+2)+f(i+1))
    return abs(y-ex(t)).max()
for A in (.5,1,1.5):
    e=[err(A,N) for N in (200,400,800,1600)];o=np.log2(np.array(e[:-1])/e[1:]);print(A,e,o);assert abs(o[-1]-2)<.15
for A in (-.5,2.5,6):
    e=[err(A,N) for N in (50,100,200)];print('nonconvergent?',A,e)
    assert e[-1]>e[0]
# marginal a=2: y'=0, starting errors O(sqrt h) -> 0; the double root -1 gives growth like n sqrt(h)
def marg(A,N):
    h=1/N;y=list(h**.5*np.array([0,1.,-1.]))
    for i in range(N-2): y.append(-(2*A-3)*(y[-1]-y[-2])+y[-3])
    return max(map(abs,y))
m2=[marg(2.,N) for N in (100,400,1600)];m1=[marg(1.,N) for N in (100,400,1600)]
print('y\'=0 max error: a=2',m2,' a=1',m1);assert m2[-1]>3*m2[0] and m1[-1]<m1[0]/3
print('PASS')
