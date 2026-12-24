"""Momentum identity on an exact Euler flow; junction force by explicit 3D end-disc quadrature."""
import math, random
import sympy as sp
# 1. identity on exact flow u=(x,2y,-3z), chi=x*y+z^2, box
x,y,z,rho=sp.symbols('x y z rho'); X=(x,y,z)
u=sp.Matrix([x,2*y,-3*z]); chi=x*y+z**2; p=-rho*u.dot(u)/2-chi+7
assert sum(sp.diff(u[i],X[i]) for i in range(3))==0
for i in range(3):   # Euler satisfied
    assert sp.simplify(rho*sum(u[j]*sp.diff(u[i],X[j]) for j in range(3))+sp.diff(p,X[i])+sp.diff(chi,X[i]))==0
box=[(0,1),(-1,2),(1,3)]
tot=sp.zeros(3,1); part=sp.zeros(3,1)
for k in range(3):
    o=[m for m in range(3) if m!=k]
    for s,val in ((-1,box[k][0]),(1,box[k][1])):
        n=sp.zeros(3,1); n[k]=s
        f=(rho*u.dot(n)*u+(p+chi)*n).subs(X[k],val)
        g=(rho*u.dot(n)*u+p*n).subs(X[k],val)
        I=lambda e: sp.integrate(sp.integrate(e,(X[o[0]],*box[o[0]])),(X[o[1]],*box[o[1]]))
        tot+=f.applyfunc(I); part+=g.applyfunc(I)
assert sp.simplify(tot)==sp.zeros(3,1); assert sp.simplify(part)!=sp.zeros(3,1)
print("integral momentum identity holds on a box (and fails without chi)")
# 2. junction: vector balance over end discs, arbitrary ambient pressure p0
random.seed(1)
for _ in range(200):
    r,q,A,a,p0=[random.uniform(.2,3) for _ in range(5)]; al=random.uniform(0,math.pi/2)
    p1=p0+r*q*q/2*(1/(4*a*a)-1/A**2)
    # Bernoulli
    assert abs(p1+r*(q/A)**2/2-(p0+r*(q/(2*a))**2/2))<1e-9*(1+abs(p1))
    ends=[((-1,0),A,p1,(q/A,0)),
          ((math.cos(al),math.sin(al)),a,p0,(q/(2*a)*math.cos(al),q/(2*a)*math.sin(al))),
          ((math.cos(al),-math.sin(al)),a,p0,(q/(2*a)*math.cos(al),-q/(2*a)*math.sin(al)))]
    assert abs(sum(S*(n[0]*v[0]+n[1]*v[1]) for n,S,_,v in ends))<1e-9
    F=[-sum(S*(r*(n[0]*v[0]+n[1]*v[1])*v[i]+(P-p0)*n[i]) for n,S,P,v in ends) for i in (0,1)]
    c=math.cos(al)
    G=r*q*q*(1/(2*A)+A/(8*a*a)-c/(2*a))
    H=r*q*q/(8*a*a*A)*((A-2*a*c)**2+4*a*a*math.sin(al)**2)
    assert abs(F[0]-G)<1e-8*(1+abs(G)) and abs(G-H)<1e-8*(1+abs(G)) and abs(F[1])<1e-9*(1+abs(G)) and G>=0
print("junction force formula, its sum-of-squares form, zero transverse part: 200 random cases OK")
