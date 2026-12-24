import mpmath as mp, random, cmath
# (b)(iii): angular integral of the bound converges; closed form 2B(1/4,1/2)
I=4*mp.quad(lambda t: mp.sin(t)**-0.5,[0,mp.pi/2])
assert abs(I-2*mp.beta(0.25,0.5))<1e-6
print("int_0^{2pi}|cos|^{-1/2} =",I)
# coefficient formula: a_n = (1/2pi) int h(Re^{it}) (Re^{it})^{-n} dt on an entire test function
h=lambda z: mp.exp(z)*(1+z)
for n,a in [(0,1),(1,2),(2,mp.mpf(3)/2)]:
    v=mp.quad(lambda t:h(2*mp.expj(t))*(2*mp.expj(t))**-n,[0,mp.pi,2*mp.pi])/(2*mp.pi)
    assert abs(v-a)<1e-9
# (a): bounded test functions, K=sup on Re z>0; ratio must be <= K/c
random.seed(1)
tests=[(lambda z:cmath.exp(-z),1),(lambda z:(1-cmath.exp(-z))/z,1),(lambda z:cmath.exp(-2*z)+3,4)]
for f,K in tests:
    for c in (0.1,0.7,2):
        w=0
        for _ in range(20000):
            z1=complex(c+random.expovariate(2)+1e-9,random.uniform(-6,6))
            z2=z1+cmath.rect(random.uniform(1e-3,1)*c*.999,random.uniform(-cmath.pi,cmath.pi))
            if z2.real<=c: continue
            w=max(w,abs(f(z1)-f(z2))/abs(z1-z2))
        assert w<=K/c+1e-9
        print("c",c,"max ratio",round(w,4),"<= K/c =",K/c)
print("PASS")
