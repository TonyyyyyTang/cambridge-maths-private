import numpy as np
from scipy.linalg import expm
M=np.array([[-10.,10],[81,-91]]);I=np.eye(2)
assert np.allclose(sorted(np.linalg.eigvals(M)),[-100,-1])
assert np.allclose(M@[10,9],[-10,-9]) and np.allclose(M@[1,-9],[-100,900])
def run(kind,h,n=3000):
    P=I+h*M if kind=='F' else np.linalg.inv(I-h*M); y=np.array([1.,0])
    for _ in range(n):
        y=P@y
        if np.linalg.norm(y)>1e12: return np.inf
    return np.linalg.norm(y)
assert run('F',.0199)<1e-3 and run('F',.0201)>1e6 and 1e-3<run('F',.02)<10
for h in (1e-2,.02,.5,10,1e4): assert run('B',h)<1e-3
# scalar domains by iteration
rng=np.random.default_rng(1)
for z in rng.uniform(-4,4,(3000,2))@[1,1j]:
    f=abs(1+z);b=abs(1-z)
    if min(abs(f-1),abs(b-1))<.02: continue
    u=v=1
    for _ in range(1500):
        u*=(1+z); v/=(1-z)
        if abs(u)>1e100:u=1e100
        if abs(v)>1e100:v=1e100
    assert (abs(u)<1e-6)==(f<1) and (abs(v)<1e-6)==(b>1)
# Milne: estimate/true local error -> 1 for a general M, and the closed form of the difference
Q=rng.normal(size=(4,4));y=rng.normal(size=4);J=np.eye(4)
for h in (1e-2,1e-3,1e-4):
    F=y+h*Q@y;B=np.linalg.solve(J-h*Q,y);ex=expm(h*Q)@y
    print(h,np.linalg.norm((B-ex)-.5*(B-F))/np.linalg.norm(B-ex),np.linalg.norm((F-ex)+.5*(B-F))/np.linalg.norm(F-ex))
    assert np.allclose(B-F,h*h*Q@Q@B,atol=1e-13)
# adaptive backward Euler, error per unit step
def adapt(d,T,y0):
    t=0;h=1e-3;y=np.array(y0,float);n=rej=0;emax=0;hs=[]
    while t<T-1e-12:
        h=min(h,T-t);B=np.linalg.solve(I-h*M,y);k=.5*np.linalg.norm(B-y-h*M@y)
        if k>h*d: h*=max(.2,.9*h*d/k);rej+=1;continue
        t+=h;y=B;n+=1;hs.append(h);emax=max(emax,np.linalg.norm(y-expm(t*M)@y0));h*=min(2,.9*h*d/max(k,1e-300))
    return n,rej,emax,max(hs)
for d in (1e-2,1e-3):
    n,rej,e,hm=adapt(d,10,[1.,0]);print("tol",d,"steps",n,"rejected",rej,"max global error",e,"bound",10*d,"largest h",hm)
    assert e<=10*d and hm>.02
# averaged (extrapolated) formula is not A-stable
R=lambda z:(2-z*z)/(2*(1-z)); assert np.isclose(R(-3.),.5*(1-3+1/4)) and abs(R(-10.))>1
print("q17D: all checks passed")
