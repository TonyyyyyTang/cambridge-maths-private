"""Blind audit checks for IB/complex-methods/sheet-1/qx14 (Joukowski map)."""
import numpy as np, sympy as sp
z=sp.symbols('z'); f=(z+1/z)/2
assert sorted(sp.solve(sp.diff(f,z),z))==[-1,1]
assert sp.simplify(f-1-(z-1)**2/(2*z))==0 and sp.simplify(f+1-(z+1)**2/(2*z))==0
assert sp.diff(f,z,2).subs(z,1)==1 and sp.diff(f,z,2).subs(z,-1)==-1
print("critical points +-1, f'' = +-1 (angles double): ok")
r,t=sp.symbols('r t',positive=True)
a=(r+1/r)/2; b=(r-1/r)/2
w=sp.expand(f.subs(z,r*(sp.cos(t)+sp.I*sp.sin(t))))
assert sp.simplify(sp.expand_complex(sp.re(w))-a*sp.cos(t))==0
assert sp.simplify(sp.expand_complex(sp.im(w))-b*sp.sin(t))==0
assert sp.simplify(a**2-b**2-1)==0
print("circle r -> ellipse a=(r+1/r)/2, b=(r-1/r)/2, a^2-b^2=1: ok")
F=lambda z:(z+1/z)/2
# angle doubling numerically
for z0 in (1,-1):
    for a1,a2 in ((.2,.9),(1.1,2.0),(-.4,.7)):
        e=1e-5; d1=F(z0+e*np.exp(1j*a1))-F(z0); d2=F(z0+e*np.exp(1j*a2))-F(z0)
        assert abs(np.exp(1j*(np.angle(d2)-np.angle(d1)))-np.exp(2j*(a2-a1)))<1e-3
print("angles doubled at +-1 numerically: ok")
# aerofoil
x,y,d,p=sp.symbols('x y d p',positive=True)
rho2=1+2*d*(1-x)
u=x*(1+d*(1-x))/rho2
assert sp.simplify(u-x*(1+1/rho2)/2)==0
T=sp.symbols('T',nonnegative=True)
num=sp.factor(sp.together(sp.diff(u.subs(x,1-T),T)))
assert sp.simplify(num+(1+d+2*d*T+2*d**2*T**2)/(1+2*d*T)**2)==0
s=1+2*d
assert sp.simplify(F(-s)+1+2*d**2/s)==0
zz=-d+(1+d)*sp.exp(sp.I*p)
ser=sp.series(f.subs(z,zz)-1,p,0,4).removeO()
assert sp.simplify(sp.expand(ser-(1+d)**2*(-p**2+sp.I*d*p**3)/2))==0
print("u monotone in x, leading edge -(1+2d^2/(1+2d)), cusp expansion: ok")
for dd in (.05,.2,1,5):
    ph=np.linspace(0,2*np.pi,2001)[1:-1]; Z=-dd+(1+dd)*np.exp(1j*ph); W=F(Z)
    assert (abs(Z)>1).all() and (np.sign(np.round(W.imag,14))==np.sign(np.round(Z.imag,14))).all()
    up=W[:999]; assert (np.diff(up.real)<0).all()
print("circle outside unit disc; upper half circle -> upper graph: ok")
# Kutta condition and lift via Blasius contour integral
U,al,dd=1.3,.17,.2; R=1+dd; G=-4*np.pi*R*U*np.sin(al)
dW=lambda Z:U*np.exp(-1j*al)-U*R**2*np.exp(1j*al)/(Z+dd)**2-1j*G/(2*np.pi*(Z+dd))
fp=lambda Z:(1-1/Z**2)/2
ph=np.linspace(0,2*np.pi,4001)[1:-1]; Z=-dd+R*np.exp(1j*ph)
assert abs(((dW(Z)*1j*R*np.exp(1j*ph)).imag)).max()<1e-10 and abs(dW(1+0j))<1e-12
zt=1+1e-6; q=abs(dW(zt)/fp(zt)); assert abs(q-2*U*np.cos(al)/R)<1e-4
N=4000; ph=2*np.pi*np.arange(N)/N; Z=8*np.exp(1j*ph); dZ=1j*Z*2*np.pi/N
force=0.5j*np.sum(dW(Z)**2/fp(Z)*dZ)   # X-iY, rho=1
Uinf=2*U; L=2*np.pi*R*Uinf**2*np.sin(al)
exp=L*1j*np.exp(1j*al)                 # lift perpendicular to stream
assert abs(force-np.conj(exp))<1e-9
print("streamline, Kutta condition, finite TE speed, lift 2 pi(1+d) rho Uinf^2 sin(alpha):  ok")
