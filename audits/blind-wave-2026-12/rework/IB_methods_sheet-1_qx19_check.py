import mpmath as mp
q=lambda F,c,w:mp.quad(F,mp.linspace(c-w,c+w,41))
for n in(.5,1/mp.sqrt(2),2.):
  for k in(0,.7,-2.3):
    a=q(lambda x:mp.exp(-n*n*x*x-1j*k*x),0,9/n); b=mp.sqrt(mp.pi)/n*mp.exp(-k*k/4/n/n); assert abs(a-b)<1e-12
    m=1.3; a=q(lambda x:mp.exp(-n*n*(x-m)**2-1j*k*x),m,9/n); assert abs(a-b*mp.exp(-1j*k*m))<1e-12
  I=q(lambda x:n/mp.sqrt(mp.pi)*mp.exp(-n*n*x*x),0,9/n); print("n",mp.nstr(n,4),"int delta_n",mp.nstr(I,14)); assert abs(I-1)<1e-12
for D,t in((.7,.4),(2.,3.)):
  for x in(0,.9,-3):
    s=mp.sqrt(D*t); a=q(lambda k:mp.exp(-D*k*k*t+1j*k*x),0,9/s)/2/mp.pi; assert abs(a-mp.exp(-x*x/4/D/t)/mp.sqrt(4*mp.pi*D*t))<1e-12
print("inverse transform ok")
g=lambda x:mp.cos(x)+x/(1+x*x)
for n in(1,10,100): print("n",n,"int delta_n g",mp.nstr(q(lambda x:n/mp.sqrt(mp.pi)*mp.exp(-n*n*x*x)*g(x),0,9/mp.mpf(n)),10),"-> g(0)=1")
print("OK")
