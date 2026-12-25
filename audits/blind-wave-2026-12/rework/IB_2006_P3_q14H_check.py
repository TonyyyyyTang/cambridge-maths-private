import numpy as np
rng=np.random.default_rng(3)
def wind(w):
    r=np.angle(np.roll(w,-1)/w); assert abs(r).max()<2.5; return r.sum()/(2*np.pi)
t1=np.linspace(0,.5,20001)[:-1]; t2=np.linspace(.5,1,20001)[:-1]
def Gam(p,R): return np.concatenate([np.polyval(p,R*np.exp(1j*np.pi*t1)),(2-2*t2)*np.polyval(p,1j*R)+(2*t2-1)*np.polyval(p,R)])
for _ in range(300):
    c=(rng.normal(size=4)+1j*rng.normal(size=4))*rng.choice([.1,1,5]); R=1.
    while abs(c[0])*R**3+abs(c[1])*R**2+abs(c[2])*R+abs(c[3])>=R**4: R*=1.01
    assert abs(wind(Gam(np.r_[1,c],R))-1)<1e-6
print('n(Gamma,0)=1 for 300 random complex quartics with R just above the threshold')
def real(r): return abs(r.imag)<1e-6
tot=bad=0; other=set()
while tot<3000:
    a,b,c,d=rng.normal(size=4)*rng.choice([1,3,10],4)
    z=np.roots([1,a,b,c,d]); q=np.roots([1,0,-b,0,d])
    n=int(((z.real>0)&(z.imag>1e-6)).sum())
    if any(real(r) for r in q) or any(real(r) and r.real>=0 for r in z): other.add(n); continue
    tot+=1; bad+=(n!=1)
assert bad==0
print('3000 random real quartics meeting the hypotheses: exactly one zero in the open first quadrant each time')
print('without the hypotheses the counts seen are',other)
