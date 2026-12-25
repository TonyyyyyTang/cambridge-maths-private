import sympy as sp, numpy as np
from scipy.optimize import brentq
F,e,h,h1,u1,g,D=sp.symbols('F eta h h1 u1 g D',positive=True)
Dsol=sp.solve(sp.Eq((u1*h1/h)**2/2+g*(h+D),u1**2/2+g*h1),D)[0]
print('depth equation:',sp.simplify(Dsol/h1-(1-h/h1-(u1**2/(g*h1))/2*(h1**2/h**2-1)))==0)
G=1-e-F/2*(1/e**2-1); c=F**sp.Rational(1,3)
print("G'(F^(1/3))=0:",sp.simplify(G.diff(e).subs(e,c))==0,' max = D*/h1:',sp.simplify(G.subs(e,c)-(1-sp.Rational(3,2)*c+F/2))==0)
e2=(F+sp.sqrt(F**2+8*F))/4
print('G(eta2)=0:',sp.simplify(G.subs(e,e2))==0)
gn=lambda e,F:1-e-F/2*(1/e**2-1)
x=np.linspace(-4,4,8001)   # crest is x[4000]=0
def prof(F,frac,trans):
    Dm=frac*(1-1.5*F**(1/3)+F/2); d=Dm*np.exp(-x**2); c=F**(1/3); out=[]
    for X,q in zip(x,d):
        up=(F<1); side=up if (X<0 or not trans) else (not up)
        lo,hi=(c,60.) if side else (1e-3,c)
        out.append(c if gn(c,F)-q<=1e-15 else brentq(lambda s:gn(s,F)-q,lo,hi,xtol=1e-14))
    return d,np.array(out)
def res(F,d,h):   # steady momentum equation with g=h1=1: u u' + h' + D' = 0, uh = sqrt(F)
    u=np.sqrt(F)/h; return np.abs(u*np.gradient(u,x)+np.gradient(h,x)+np.gradient(d,x))[1:-1].max()
for F in (.2,.6,2.,5.):
    d,h=prof(F,.8,False); sf=h+d; i=4000
    print(f'F={F} D_max=0.8D*: h crest {h[i]:.4f} (1 at ends {h[0]:.4f},{h[-1]:.4f}), critical {F**(1/3):.4f}, h monotone each side',bool(np.all(np.diff(h[:i+1])*(1 if F>1 else -1)>=-1e-12)),f'surface change at crest {sf[i]-1:+.4f}, momentum residual {res(F,d,h):.1e}')
    d,h=prof(F,1.,True); e2=(F+np.sqrt(F*F+8*F))/4
    print(f'   D_max=D*: crest {h[i]:.5f}, downstream {h[-1]:.5f} vs formula {e2:.5f}, monotone',bool(np.all(np.diff(h)*(1 if F>1 else -1)>=-1e-9)),f'residual {res(F,d,h):.1e}, slopes at crest {(h[i]-h[i-40])/.04:.4f},{(h[i+40]-h[i])/.04:.4f}, predicted {np.sign(F-1)*np.sqrt(F**(1/3)*2*d[i]/3):.4f}, Froude^2 downstream {F/h[-1]**3:.3f}')
