import cmath, math, random
random.seed(1)
c,R=1.7,1.9
s=lambda z: cmath.sqrt(z-c)*cmath.sqrt(z+c)   # cut [-c,c], ~z at infinity
f=lambda z:(z+s(z))/c
a=c/2*(R+1/R); b=c/2*(R-1/R)
phi=lambda z:2/math.pi*cmath.log((f(z)-R)/(f(z)+R)).imag
for _ in range(2000):
    z=complex(random.uniform(-6,6),random.uniform(-6,6))
    if abs(z.imag)<1e-2: continue
    F=f(z)
    assert abs(F)>1 and abs(1/F-(z-s(z))/c)<1e-10 and abs(c/2*(F+1/F)-z)<1e-10
    h=1e-5; assert abs((f(z+h)-f(z-h))/(2*h)-F/s(z))<1e-4*max(1,abs(F/s(z)))
    ext=(z.real/a)**2+(z.imag/b)**2>1
    assert ext==(abs(F)>R)==(((F-R)/(F+R)).real>0)
    if (z.real/a)**2+(z.imag/b)**2>1.3:
        h=1e-3
        L=(phi(z+h)+phi(z-h)+phi(z+1j*h)+phi(z-1j*h)-4*phi(z))/h**2
        assert abs(L)<1e-4,(z,L)
for k in range(1,60):
    t=math.pi*k/60
    z=complex(a*math.cos(t),b*math.sin(t))
    assert abs(abs(f(z))-R)<1e-12
    z*=1+1e-9
    assert abs(phi(z)-1)<1e-5 and abs(phi(z.conjugate())+1)<1e-5
assert abs(phi(1e7*cmath.exp(1j)))<1e-6
print("11.2C: branch, inverse, derivative f/sqrt, ellipse/exterior, half-plane, Laplace, BCs, decay all OK")
