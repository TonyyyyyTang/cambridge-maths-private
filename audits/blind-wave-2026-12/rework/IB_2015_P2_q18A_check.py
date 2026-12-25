import sympy as sp, numpy as np
from scipy.integrate import solve_ivp, quad
x,y,z,b,k,l,n,p,a,I,ph=sp.symbols('x y z b k l n p a I phi',real=True)
B=b*sp.Matrix([x+p*y,y+l*z,z+k*z+n*x])
curl=[B[2].diff(y)-B[1].diff(z),B[0].diff(z)-B[2].diff(x),B[1].diff(x)-B[0].diff(y)]
div=B[0].diff(x)+B[1].diff(y)+B[2].diff(z)
s=sp.solve([sp.expand(e/b) for e in curl+[div]],[k,l,n,p],dict=True); print(s); B=B.subs(s[0])
r=sp.symbols('r',positive=True); P={x:r*sp.cos(ph),y:r*sp.sin(ph)}
flux=sp.integrate(sp.integrate(B[2].subs(P)*r,(r,0,a)),(ph,0,2*sp.pi)); print("flux up",sp.factor(flux))
dl=sp.Matrix([-a*sp.sin(ph),a*sp.cos(ph),0])      # anticlockwise from above
Bl=B.subs({x:a*sp.cos(ph),y:a*sp.sin(ph)})
Fa=(I*dl.cross(Bl)).applyfunc(lambda e:sp.simplify(sp.integrate(sp.expand(e),(ph,0,2*sp.pi))))
print("F (anticlockwise I)",list(Fa),"F (clockwise I)",list(-Fa))
assert flux==-2*sp.pi*a**2*b*z and list(-Fa)==[0,0,2*sp.pi*a**2*b*I]
# dynamics from Faraday + line-integral force
for bv in (0.7,-0.7):
    av,R,m,v0=.6,1.3,.8,2.
    def F(I0): return quad(lambda q:(I0*np.cross([-av*np.sin(q),av*np.cos(q),0],[bv*av*np.cos(q),bv*av*np.sin(q),0]))[2],0,2*np.pi)[0]
    F1=F(1.); Ia=lambda v:-(-2*np.pi*av**2*bv*v)/R
    ev=lambda t,w:w[1]-v0/2
    so=solve_ivp(lambda t,w:[w[1],F1*Ia(w[1])/m,R*Ia(w[1])**2],(0,60),[0,v0,0],events=ev,rtol=1e-10,atol=1e-12)
    K=4*np.pi**2*av**4*bv**2; th=so.t_events[0][0]
    print("t_half",th,m*R*np.log(2)/K,"z_inf",so.y[0,-1],m*R*v0/K,"heat",so.y[2,-1],m*v0**2/2,"heat-rate ratio",(Ia(so.y_events[0][0][1])/Ia(v0))**2)
    assert abs(th-m*R*np.log(2)/K)<1e-6 and abs(so.y[0,-1]-m*R*v0/K)<1e-6 and abs(so.y[2,-1]-m*v0**2/2)<1e-6
print("PASS")
