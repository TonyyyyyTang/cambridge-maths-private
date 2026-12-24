import mpmath as mp
J=mp.besselj;mp.mp.dps=30
def phi(r,t,z):
    return J(1,4*r)/J(1,4)*mp.e**(-4*z)*mp.cos(t)+J(2,4*r)/J(2,4)*mp.e**(-4*z)*mp.sin(2*t)+2*J(2,r)/J(2,1)*mp.e**(-z)*mp.sin(2*t)
def lap(f,r,t,z):
    d=lambda n:mp.diff(f,(r,t,z),n)
    return d((2,0,0))+d((1,0,0))/r+d((0,2,0))/r**2+d((0,0,2))
for p in [(.3,.7,.2),(.8,2.1,1.1),(.55,4,.05)]:
    p=tuple(map(mp.mpf,p));print("laplacian",mp.nstr(lap(phi,*p),3));assert abs(lap(phi,*p))<1e-10
    r,t,z=p;assert abs(phi(1,t,z)-(mp.e**(-4*z)*(mp.cos(t)+mp.sin(2*t))+2*mp.e**(-z)*mp.sin(2*t)))<1e-25
print("J1(4),J2(4),J2(1) =",[mp.nstr(J(*a),8) for a in((1,4),(2,4),(2,1))])
j=mp.besseljzero(0,1);w=lambda r,t,z:J(0,j*r)*mp.e**(-j*z)
print("non-uniqueness mode: laplacian",mp.nstr(lap(w,mp.mpf('.4'),mp.mpf(1),mp.mpf('.3')),3)," at r=1:",mp.nstr(w(1,0,.3),3)," at centre:",mp.nstr(w(0,0,0),3))
