import mpmath as mp, random
mp.mp.dps=50; random.seed(1)
def interp(xs,ys,x): return mp.fsum(y*mp.fprod((x-xj)/(xi-xj) for xj in xs if xj!=xi) for xi,y in zip(xs,ys))
F=[('exp',mp.exp,lambda n,t:mp.exp(t)),('sin3x',lambda t:mp.sin(3*t),lambda n,t:mp.mpf(3)**n*mp.sin(3*t+n*mp.pi/2)),
   ('1/(1+t)',lambda t:1/(1+t),lambda n,t:(-1)**n*mp.factorial(n)/(1+t)**(n+1))]
cnt=0
for n in range(0,8):
  for name,f,d in F:
    for _ in range(12):
      xs=[mp.mpf(random.random())*2 for _ in range(n+1)]; x=mp.mpf(random.random())*2
      # value that f^{(n+1)}(xi) must take; must lie in the range of f^{(n+1)} on the hull
      q=(f(x)-interp(xs,[f(z) for z in xs],x))*mp.factorial(n+1)/mp.fprod(x-z for z in xs)
      lo,hi=min(xs+[x]),max(xs+[x]); v=[d(n+1,lo+(hi-lo)*k/400) for k in range(401)]
      tol=mp.mpf('1e-3')*max(map(abs,v))   # grid resolution of the sampled range
      assert min(v)-tol<=q<=max(v)+tol,(name,n); cnt+=1
  # monic t^{n+1}: derivative constant (n+1)!, so error is exactly the product (constant and sign)
  xs=[mp.mpf(random.random()) for _ in range(n+1)];x=mp.mpf('1.37')
  assert abs(x**(n+1)-interp(xs,[z**(n+1) for z in xs],x)-mp.fprod(x-z for z in xs))<1e-35
print("PASS:",cnt,"random cases n=0..7 have required f^(n+1)(xi) in range; exact for t^(n+1)")
