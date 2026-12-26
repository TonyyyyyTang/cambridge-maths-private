import sympy as sp, math, random
h,z=sp.symbols('h z'); f=sp.Function('f')
F=[sp.Symbol(f'f{k}') for k in range(4)]
# f(y+z)=sum F_k z^k/k!
fz=lambda s:sum(F[k]*s**k/sp.factorial(k) for k in range(4))
y=sp.Integer(0)       # Picard iteration for y(t+h)-y(t)
for _ in range(5): y=sp.integrate(sp.expand(fz(y)),(h,0,h)); y=sum(sp.expand(y).coeff(h,k)*h**k for k in range(5))
num=h/4*(F[0]+3*fz(sp.Rational(2,3)*h*F[0]))
d=sp.expand(y-num); cs=[sp.factor(d.coeff(h,k)) for k in range(5)]
print('defect coeffs',cs); assert cs[1]==cs[2]==0 and sp.simplify(cs[3]-F[0]*F[1]**2/6)==0
# f=sin y + 1/2, K=1, (exact solution via fine RK4)
g=lambda u:math.sin(u)+.5
phi=lambda u,h:(g(u)+3*g(u+2/3*h*g(u)))/4
random.seed(0); m=0
for _ in range(100000):
    u=random.uniform(-9,9); v=u+random.uniform(-1,1)*10**random.uniform(-4,1); H=random.uniform(0,3)
    if u!=v: m=max(m,abs(phi(u,H)-phi(v,H))/abs(u-v)/(1+H/2))
print('max Lipschitz ratio/(K+hK^2/2)',m); assert m<=1+1e-9
def ref(y0,T,N):
    h=T/N; out=[y0]; y=y0
    for _ in range(N):
        a=g(y);b=g(y+h/2*a);c=g(y+h/2*b);d=g(y+h*c); y+=h*(a+2*b+2*c+d)/6; out.append(y)
    return out
T=2; R=ref(.3,T,6400)
def err(N,e0):
    y=.3+e0; m=abs(e0)
    for n in range(N): y+=T/N*phi(y,T/N); m=max(m,abs(y-R[(n+1)*(6400//N)]))
    return m
E=[err(N,0) for N in (100,200,400)]; print('errors',E,'orders',[math.log2(E[i]/E[i+1]) for i in (0,1)])
assert all(abs(math.log2(E[i]/E[i+1])-2)<.1 for i in (0,1))
C=max(E[i]*n*n/4 for i,n in enumerate((100,200,400)))
for e0 in (.5,.01,-.2):
    for N in (100,400): assert err(N,e0)<=math.exp(T)*(abs(e0)+C*(T/N)**2)
print('PASS')
