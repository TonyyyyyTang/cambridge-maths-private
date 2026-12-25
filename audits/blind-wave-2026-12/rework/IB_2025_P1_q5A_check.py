import sympy as sp, numpy as np
a,z,w=sp.symbols('alpha z w')
rho=w**3+(2*a-3)*(w**2-w)-1
print('factor',sp.factor(rho))
for sg in(-1,1):
    sig=a*(w**2+sg*w)
    ser=sp.series((rho-z*sig).subs(w,sp.exp(z)),z,0,6).removeO()
    print('sign','+' if sg>0 else '-',[sp.factor(sp.expand(ser).coeff(z,j)) for j in range(6)])
for al in(-.5,0,.01,1,1.99,2,2.5,6):
    print('alpha',al,'max|root|',max(abs(np.roots([1,2*al-3,3-2*al,-1]))).round(5))
# y'=-2 t y^2, y(0)=1, y=1/(1+t^2)
f=lambda t,y:-2*t*y*y; ex=lambda t:1/(1+t*t)
def err(al,N,sg,T=1.):
    h=T/N; y=[ex(j*h) for j in range(3)]
    for n in range(N-2):
        y.append(-(2*al-3)*(y[n+2]-y[n+1])+y[n]+h*al*(f((n+2)*h,y[n+2])+sg*f((n+1)*h,y[n+1])))
        if abs(y[-1])>1e8:return np.inf
    return max(abs(y[j]-ex(j*h)) for j in range(N+1))
for sg in(1,-1):
  for al in(.3,1.,1.7,2.,2.3,6.,-.3):
    e=[err(al,N,sg) for N in(100,200,400,800)]
    print('sign','+' if sg>0 else '-','alpha',al,['%.2e'%q for q in e],'last ratio',round(e[2]/e[3],2) if np.isfinite(e[3]) else 'diverges')
