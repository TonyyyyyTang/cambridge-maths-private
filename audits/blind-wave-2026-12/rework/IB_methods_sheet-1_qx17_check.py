"""Direct 2D quadrature with Gaussian nascent delta and delta', no change of variables."""
import numpy as np
def I(f,e,h=0.0015,X=1.6):
    x=(np.arange(int(X/h))+0.5)*h
    x,y=np.meshgrid(x,x); s=x*x+y*y; t=x*x-y*y
    g=lambda u:np.exp(-u*u/(2*e*e))/(e*np.sqrt(2*np.pi))
    dg=-(s-1)/e**2*g(s-1)
    return 4*np.sum(f(s)*dg*g(t))*h*h       # integrand even in x and y
tests={"exp(s)":(np.exp,0.0),"s^3":(lambda s:s**3,1-3),"1":(lambda s:1+0*s,1.0),
       "sin(2s)":(lambda s:np.sin(2*s),np.sin(2)-2*np.cos(2))}
for n,(f,ex) in tests.items():
    A,B=I(f,.04),I(f,.02); r=(4*B-A)/3      # error O(e^2): Richardson
    print(f"{n:8s} eps=.04 {A:.5f} eps=.02 {B:.5f} extrap {r:.5f}  f(1)-f'(1)={ex:.5f}")
    assert abs(r-ex)<2e-3
print("PASS")
