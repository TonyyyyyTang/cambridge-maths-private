import sympy as sp, math
a,b,h=sp.symbols('alpha beta h')
D=sp.symbols('d1:5')  # y',y'',y''',y'''' at t_n
y=lambda s:sum(D[k-1]*s**k/sp.factorial(k) for k in range(1,5))
f=lambda s:sum(D[k-1]*s**(k-1)/sp.factorial(k-1) for k in range(1,5))
eta=sp.expand(y(2*h)-y(h)-h*((1+a)*f(2*h)+b*f(h)-(a+b)*f(0)))
c=[sp.factor(eta.coeff(h,k).coeff(D[k-1])) for k in range(1,5)]
print('defect coefficients h^k y^(k):',c)
assert c[0]==0
s=sp.solve([c[1],c[2]],[a,b],dict=True); print('order 3:',s)
assert s==[{a:sp.Rational(-7,12),b:sp.Rational(2,3)}]
assert c[3].subs(s[0])==sp.Rational(-1,24)
assert sp.solve(c[1].subs(a,-1),b)==[sp.Rational(3,2)]
assert c[2].subs({a:-1,b:sp.Rational(3,2)})==sp.Rational(5,12)
# y'=cos(t) y, y=exp(sin t); exact y1; observed orders on [0,3]
def err(A,B,N):
    h=3/N; Y=[1.0,math.exp(math.sin(h))]
    for n in range(N-1):
        r=Y[-1]+h*(B*math.cos((n+1)*h)*Y[-1]-(A+B)*math.cos(n*h)*Y[-2])
        Y.append(r/(1-h*(1+A)*math.cos((n+2)*h)))
    return max(abs(v-math.exp(math.sin(i*h))) for i,v in enumerate(Y))
for A,B,p in [(-7/12,2/3,3),(-1,.4,1),(-1,1.5,2),(.7,-2.,1),(2.,3.,1),(-3.,1.,1)]:
    e=[err(A,B,N) for N in (1000,2000)]; o=math.log2(e[0]/e[1])
    print(A,B,'err',e,'order',round(o,3)); assert abs(o-p)<.1
print('PASS')
