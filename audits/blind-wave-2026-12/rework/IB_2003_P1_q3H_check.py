import sympy as sp, numpy as np
from fractions import Fraction as F
x=[1,3,5,10,12]; y=[58,55,40,37,22]
a,b=sp.symbols('a b'); xb=sp.Rational(sum(x),5)
S=sum((yi-a-b*(xi-xb))**2 for xi,yi in zip(x,y))
s=sp.solve([sp.diff(S,a),sp.diff(S,b)],[a,b])
Sxx=sum((xi-xb)**2 for xi in x); Sxy=sum((xi-xb)*yi for xi,yi in zip(x,y))
print(xb,Sxx,Sxy,s,[float(v) for v in s.values()])
assert Sxy==sp.Rational(-2574,10) and Sxx==sp.Rational(868,10)
assert s[a]==sp.Rational(424,10) and s[b]==Sxy/Sxx==sp.Rational(-1287,434)
pred=s[a]+s[b]*(8-xb); print("pred",pred,float(pred))
c=np.polyfit(x,y,1); print(c); assert abs(np.polyval(c,8)-float(pred))<1e-9 and abs(float(pred)-37.0622)<1e-4
print("PASS q3H")
