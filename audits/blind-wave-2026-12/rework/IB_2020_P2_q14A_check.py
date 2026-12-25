import sympy as sp, numpy as np
from scipy.integrate import solve_ivp, quad
x,k=sp.symbols('x k',real=True); a,hb,m=sp.symbols('a hbar m',positive=True)
V=-hb**2/m*a**2/sp.cosh(a*x)**2
def res(psi,E): return -hb**2/(2*m)*sp.diff(psi,x,2)+V*psi-E*psi
psi=sp.exp(sp.I*k*x)*(a*sp.tanh(a*x)-sp.I*k)
r=res(psi,hb**2*k**2/(2*m))/sp.exp(sp.I*k*x)
assert sp.simplify(sp.expand(r.rewrite(sp.exp)))==0
b=a*sp.sech(a*x); assert sp.simplify(res(b,-hb**2*a**2/(2*m)).rewrite(sp.exp))==0
assert sp.simplify((sp.exp(-a*x)*a*(sp.tanh(a*x)+1)-b).rewrite(sp.exp))==0
print("symbolic: scattering E=hbar^2k^2/2m, bound E=-hbar^2a^2/2m, k=ia gives a sech(ax)")
# independent numerical scattering: integrate back from pure outgoing wave (hbar=m=1)
def scat(kv,av,g=1.0,L=25):
    f=lambda t,y:[y[1],(-2*g*av**2/np.cosh(av*t)**2-kv**2)*y[0]]
    s=solve_ivp(f,[L,-L],[np.exp(1j*kv*L),1j*kv*np.exp(1j*kv*L)],rtol=1e-10,atol=1e-12)
    y,d=s.y[:,-1]; A=(y+d/(1j*kv))/2*np.exp(1j*kv*L); B=(y-d/(1j*kv))/2*np.exp(-1j*kv*L)
    return abs(B/A)**2,abs(1/A)**2,1/A
for kv,av in((.3,1),(1,1),(2,.7)):
    R,T,t=scat(kv,av); assert R<1e-12 and abs(T-1)<1e-7
    assert abs(t-(1j*kv-av)/(1j*kv+av))<1e-6; print("k,a",kv,av,"Pref",R,"Ptr",T)
assert scat(.3,1,g=.6)[0]>1e-2; print("control: other depth does reflect",scat(.3,1,g=.6)[0])
# number and energy of bound states by finite differences, a=1.3
av=1.3;n=2000;X=np.linspace(-12,12,n);h=X[1]-X[0]
from scipy.linalg import eigh_tridiagonal
w=eigh_tridiagonal(1/h**2-av**2/np.cosh(av*X)**2,-np.ones(n-1)/(2*h*h),select='i',select_range=(0,1))[0]
print("lowest levels",w,"expected bound",-av**2/2); assert abs(w[0]+av**2/2)<1e-3 and w[1]>0
assert abs(quad(lambda t:(av/np.cosh(av*t))**2,-40,40)[0]-2*av)<1e-8
print("norm integral = 2a, so |N|=1/sqrt(2a)")
