import numpy as np
th=2*np.pi*np.arange(4096)/4096; w=np.exp(1j*th)
wind=lambda F,dF,a,r:np.mean(dF(a+r*w)/F(a+r*w)*r*w)
# non-vanishing f_n=(1+z/(3n))^n on |z|<2 (zero at -3n) -> exp(z/3): integrals 0 and limit 0
for n in (1,5,50):
    v=wind(lambda z:(1+z/(3*n))**n,lambda z:(1+z/(3*n))**(n-1)/3,0,1.); assert abs(v)<1e-10
assert abs(wind(lambda z:np.exp(z/3),lambda z:np.exp(z/3)/3,0,1.))<1e-10
# limit with a zero of order 2 at a: integral 2, and approximants must vanish near a (contrapositive)
F=lambda z:z**2*np.exp(z); dF=lambda z:(2*z+z*z)*np.exp(z)
print("integral for z^2 e^z:",wind(F,dF,0,.5).real); assert abs(wind(F,dF,0,.5)-2)<1e-10
for n in (10,100,1000):
    v=wind(lambda z:F(z)+1/n,dF,0,.5); print("n =",n,"zeros of f+1/n in disc:",round(v.real,8)); assert abs(v-2)<1e-8
# derivative estimate |f_n'-f'| on |z|<=r  <= (2/r) sup_{|z|<=2r}|f_n-f|
r=.5; Z=np.linspace(0,1,40)[:,None]*w[None,::16]
for n in (2,20,200):
    d=lambda z:(1+z/n)**n-np.exp(z); dd=lambda z:(1+z/n)**(n-1)-np.exp(z)
    assert abs(dd(r*Z)).max()<=2/r*abs(d(2*r*Z)).max()
print("Cauchy estimate for derivatives: OK")
