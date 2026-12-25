import sympy as sp, numpy as np
from scipy.integrate import quad, solve_ivp
x,t,ph=sp.symbols('x t phi',real=True);h=sp.symbols('hbar',positive=True)
B=sp.tan(ph-sp.I*t)/(2*h); print('(3):',sp.simplify(sp.diff(B,t)+sp.I/(2*h)+2*sp.I*h*B**2))
A=sp.cos(ph-sp.I*t)**sp.Rational(-1,2); print('A eq:',sp.simplify(sp.diff(A,t)+sp.I*h*A*B))
P=A*sp.exp(-B*x**2); r=sp.I*h*sp.diff(P,t)+h**2/2*sp.diff(P,x,2)+x**2/2*P
print('TDSE residual:',abs(complex((r/P).subs({x:.7,t:.6,ph:.5,h:1.3}).evalf())))
f,H=0.5,1.3
for T in (0,0.6,2,5):
    b=complex(np.tan(f-1j*T)/(2*H)); w=lambda q:np.exp(-2*b.real*q*q); sd=1/np.sqrt(4*b.real); I=lambda g:quad(g,-14*sd,14*sd,points=[0],limit=400)[0]
    N=I(w); x2=I(lambda q:q*q*w(q))/N
    # <p^2> from -hbar^2 Psi* Psi'' directly
    p2=-H*H*I(lambda q:((4*b*b*q*q-2*b)*w(q)).real)/N
    print(T,x2,1/(4*b.real),H*(np.cosh(2*T)+np.cos(2*f))/(2*np.sin(2*f)),'|',p2,4*H*H*abs(b)**2*x2,H*(np.cosh(2*T)-np.cos(2*f))/(2*np.sin(2*f)),'| asym',H*np.exp(2*T)/(4*np.sin(2*f)),'| norm const',abs(np.cos(f-1j*T))**-1*N)
