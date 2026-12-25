import numpy as np
rng=np.random.default_rng(0)
# (a) f not a contraction (not even continuous in the 2nd example), f^2 a contraction
M=np.array([[0,2],[1/8,0]]); b=np.array([1.,-3]); f=lambda v:M@v+b
fix=np.linalg.solve(np.eye(2)-M,b); v=np.array([50.,-70]); 
for _ in range(200): v=f(v)
print("(a) ||M||,||M^2||:",np.linalg.norm(M,2),np.linalg.norm(M@M,2),"limit-fixed:",np.abs(v-fix).max()); assert np.allclose(v,fix)
h=lambda t:0. if t!=np.sqrt(2) else 1.; print("    discontinuous h: h(h(t))=0 always:",all(h(h(t))==0 for t in [0,1,np.sqrt(2)]))
# (b) f(x)=x-x^2/2 on [0,1]: strict but no uniform k
g=lambda t:t-t*t/2; X=rng.random((10**5,2)); X=X[X[:,0]!=X[:,1]]; r=abs(g(X[:,0])-g(X[:,1]))/abs(X[:,0]-X[:,1]); z=np.array([1e-6,2e-6])
print("(b) max ratio sample",r.max(),"near 0:",abs(g(z[0])-g(z[1]))/1e-6); assert r.max()<1
grid=np.linspace(0,1,10001); assert np.argmin(abs(g(grid)-grid))==0
# (c) bounded orbit needed: sqrt(1+x^2) strictly shrinks distances, no fixed point, unbounded orbit
k=lambda t:np.sqrt(1+t*t); t=0.
for i in range(10000): t=k(t)
Y=rng.normal(size=(10**5,2))*5; assert (abs(k(Y[:,0])-k(Y[:,1]))<abs(Y[:,0]-Y[:,1])).all(); print("(c) sqrt(1+x^2): strict; f^10000(0) =",t,"(unbounded, =sqrt(n))")
a=1.0; R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]); F=lambda v:R@(v/np.sqrt(1+v@v))+np.array([.3,.1])
v=np.array([9.,-9.]); 
for i in range(5000): v=F(v)
print("    bounded example in R^2, |F(v)-v| =",np.linalg.norm(F(v)-v)); assert np.allclose(F(v),v)
