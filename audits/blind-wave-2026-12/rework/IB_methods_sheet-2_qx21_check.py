import numpy as np
def d(u,e): return np.exp(-u*u/(2*e*e))/(e*np.sqrt(2*np.pi))
def I(f,phi,a,b,e,N=4000001):
    x=np.linspace(a,b,N); return float(np.sum(f(x)*d(phi(x),e))*(x[1]-x[0]))
f=lambda x: np.cos(x)+x**2
e=1e-4
def show(name,num,ex):
    print(f"{name}: numeric {num:.7f} exact {ex:.7f}"); assert abs(num-ex)<1e-5
c=0.5
show("increasing x^3+x-0.625",I(f,lambda x:x**3+x-0.625,-1,2,e),f(c)/(3*c*c+1))
show("decreasing 0.625-x-x^3",I(f,lambda x:0.625-x-x**3,-1,2,e),f(c)/(3*c*c+1))
z=np.pi*np.arange(-1,3)
show("general sin x on [-4,7]",I(f,np.sin,-4,7,e),sum(f(z)))
show("general x(x-1)(x+2)",I(f,lambda x:x*(x-1)*(x+2),-3,3,e),f(0)/2+f(1)/3+f(-2)/6)
for a in(3,-0.4): show(f"delta(at), a={a}",I(f,lambda t:a*t,-2,2,e),f(0)/abs(a))
for a in(0.5,-1.7): show(f"|x| delta(x^2-a^2), a={a}",I(abs,lambda x:x*x-a*a,-4,4,e),1)
v=I(abs,lambda x:x*x,-1,1,1e-3); print("a=0, even regularisation:",round(v,6),"(not 1, so a!=0 is needed)"); assert abs(v-.5)<1e-3
