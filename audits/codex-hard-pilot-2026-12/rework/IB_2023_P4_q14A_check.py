import numpy as np
from scipy.integrate import quad,dblquad
g=lambda x,t,D:np.exp(-x*x/(4*D*t))/np.sqrt(4*np.pi*D*t)
# (a) Theta=exp(-x^2): compare the convolution with direct numerical inversion of the transform
D=.7
for x,t in ((.3,.5),(-1.1,1.4)):
    a=quad(lambda s:np.exp(-s*s)*g(x-s,t,D),-12,12)[0]
    b=quad(lambda k:np.sqrt(np.pi)*np.exp(-k*k/4-D*k*k*t)*np.cos(k*x),-30,30,limit=200)[0]/(2*np.pi)
    assert abs(a-b)<1e-9
# (b) manufactured solution u=sin(t)exp(-x^2), f=u_t-D u_xx
f=lambda x,t:np.exp(-x*x)*(np.cos(t)-D*np.sin(t)*(4*x*x-2))
for x,t in ((.4,1.3),(-.9,.6)):
    # substitute y=x+2 sqrt(D s) w to remove the integrable singularity at tau=t
    v=dblquad(lambda w,s:f(x+2*np.sqrt(D*s)*w,t-s)*np.exp(-w*w)/np.sqrt(np.pi),0,t,-8,8)[0]
    assert abs(v-np.sin(t)*np.exp(-x*x))<1e-7,(v,)
# (c) solve the problem in Fourier space: decay to t=1, kick, decay; invert numerically
A=np.sqrt(np.e/2)
def th(x,t,D,A): return g(x-2*np.sqrt(D),t,D)-(A*g(x+2*np.sqrt(D),t-1,D) if t>1 else 0)
for D in (.3,1.,2.5):
    r=np.sqrt(D)
    for x,t in ((0,2),(.8,2),(-1.5,1.6),(.5,.7)):
        F=lambda k:np.exp(-2j*k*r-D*k*k*t)-(A*np.exp(2j*k*r-D*k*k*(t-1)) if t>1 else 0)
        K=12/r
        v=quad(lambda k:(F(k)*np.exp(1j*k*x)).real,-K,K,limit=400)[0]/(2*np.pi)
        assert abs(v-th(x,t,D,A))<1e-8
    assert abs(th(0,2,D,A))<1e-14
    assert abs(th(0,2,D,1.1*A))>1e-3
print("q14A: all checks passed")
