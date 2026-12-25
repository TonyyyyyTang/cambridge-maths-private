import numpy as np
from scipy.integrate import quad
s=lambda x:1/(1+abs(x))
def sn(x,n):
  d=abs(x)-n
  return s(x) if d<=0 else s(n)*(1 if d<=1 else d**-2)
for n in (1,3,10,50):
  xs=np.concatenate([np.linspace(-n-60,n+60,200001),[1e4,1e6,-1e6]])
  sup=max(abs(sn(x,n)-s(x)) for x in xs)
  I=2*(quad(s,0,n)[0]+quad(lambda x:sn(x,n),n,n+1)[0]+quad(lambda x:sn(x,n),n+1,np.inf)[0])
  jump=max(abs(sn(e*n*(1+1e-9),n)-sn(e*n,n)) for e in (1,-1))
  print(n,"sup",sup,"<=",s(n),"integral",I,"formula",2*np.log(1+n)+4*s(n),"jump",jump)
  assert sup<=s(n) and np.isclose(I,2*np.log(1+n)+4*s(n)) and jump<1e-7
# evenness needed: s(x)=1/(1+|x|) (x>=0), 1/(1+2|x|) (x<0) is a non-even example
n=2; print("non-even s: s(-2)=",1/(1+2*2),"but limit from x<-2 is s(2)=",1/3)
