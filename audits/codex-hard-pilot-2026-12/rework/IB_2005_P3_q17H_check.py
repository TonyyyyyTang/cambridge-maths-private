import sympy as sp
x,y,z,t=sp.symbols('x y z t',real=True); k,w,c=sp.symbols('k omega c',positive=True); i=sp.I
g2=w**2/c**2-k**2; ph=sp.exp(i*(k*z-w*t)); psi=sp.Function('psi')(x,y)
def curl(A):return sp.Matrix([sp.diff(A[2],y)-sp.diff(A[1],z),sp.diff(A[0],z)-sp.diff(A[2],x),sp.diff(A[1],x)-sp.diff(A[0],y)])
def div(A):return sp.diff(A[0],x)+sp.diff(A[1],y)+sp.diff(A[2],z)
def red(e):
    e=sp.expand(sp.simplify(e/ph).doit()); return sp.simplify(e.subs(sp.diff(psi,x,2),-g2*psi-sp.diff(psi,y,2)))
def maxwell(e,b):
    E,B=e*ph,b*ph
    r=[div(E),div(B),*(curl(E)+sp.diff(B,t)),*(curl(B)-sp.diff(E,t)/c**2)]
    return [red(q) for q in r]
px,py=sp.diff(psi,x),sp.diff(psi,y); ez=i*(k-w**2/(k*c**2))*psi
TMe=sp.Matrix([px,py,ez]); TMb=w/(k*c**2)*sp.Matrix([-py,px,0])
TEb=sp.Matrix([px,py,ez]); TEe=w/k*sp.Matrix([py,-px,0])
print("TM residuals",maxwell(TMe,TMb)); print("TE residuals",maxwell(TEe,TEb))
assert all(q==0 for q in maxwell(TMe,TMb)+maxwell(TEe,TEb))
# TE is -c times the dual of TM
assert sp.simplify(TEe+c*(c*TMb))==sp.zeros(3,1) and sp.simplify(TEb+c*(-TMe/c))==sp.zeros(3,1)
# boundary conditions on a rectangle (0,a)x(0,b), and swapped psi failing
a,b=sp.symbols('a b',positive=True)
S=sp.sin(sp.pi*x/a)*sp.sin(2*sp.pi*y/b); C=sp.cos(sp.pi*x/a)*sp.cos(2*sp.pi*y/b)
def bc(e,bb,P):
    e=e.subs(psi,P).doit(); bb=bb.subs(psi,P).doit(); out=[]
    for var,val,n in((x,0,(1,0,0)),(x,a,(1,0,0)),(y,0,(0,1,0)),(y,b,(0,1,0))):
        n=sp.Matrix(n); out+= [sp.simplify(q.subs(var,val)) for q in [*n.cross(e),n.dot(bb)]]
    return all(q==0 for q in out)
r=(bc(TMe,TMb,S),bc(TEe,TEb,C),bc(TMe,TMb,C),bc(TEe,TEb,S)); print("BC: TM Dirichlet, TE Neumann, TM Neumann, TE Dirichlet =",r); assert r==(True,True,False,False)
# generic normal: identities used in the proof
nx,ny=sp.symbols('n_x n_y',real=True); n=sp.Matrix([nx,ny,0])
assert sp.simplify(n.dot(TMb)+w/(k*c**2)*(nx*py-ny*px))==0 and sp.simplify(n.cross(TEe)[2]+w/k*(nx*px+ny*py))==0
print("general-normal identities hold")
