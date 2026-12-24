"""Audit check, sheet 2 q1: coefficients, radii of convergence, other branches."""
import sympy as sp, mpmath as mp
z=sp.symbols('z'); k=sp.symbols('k',integer=True,nonzero=True)
def co(f,n): 
    s=sp.series(f,z,0,n+1).removeO(); return [sp.simplify(s.coeff(z,j)) for j in range(n+1)]
a=co(z/sp.log(1+z),3); print('(i)',a); assert a[:3]==[1,sp.Rational(1,2),-sp.Rational(1,12)]
b=co(sp.sqrt(sp.cos(z))-1,4); print('(ii)',b); assert b==[0,0,-sp.Rational(1,4),0,-sp.Rational(1,96)]
c=co(sp.log(1+sp.exp(z)),2); print('(iii)',c); assert sp.simplify(c[0]-sp.log(2))==0 and c[1]==sp.Rational(1,2)
d=co(sp.exp(sp.exp(z)),2); print('(iv)',d); assert d==[sp.E]*3
L=2*sp.pi*sp.I*k
e=co(z/(L+sp.log(1+z)),2); print('(i) branch k:',e)
assert e[0]==0 and sp.simplify(e[1]-1/L)==0 and sp.simplify(e[2]-1/(4*sp.pi**2*k**2))==0
h=co(-sp.sqrt(sp.cos(z))-1,2); print('(ii) other root:',h); assert h==[-2,0,sp.Rational(1,4)]
# radii: Taylor coefficients at 60 digits by contour integral (trapezium rule), ratio estimates
mp.mp.dps=60
def tc(f,r,N,M=1024):
    v=[f(r*mp.expjpi(mp.mpf(2)*j/M)) for j in range(M)]
    return [sum(v[j]*mp.expjpi(-mp.mpf(2)*j*n/M) for j in range(M))/M/mp.mpf(r)**n for n in N]
def rad(f,r,n,step,p):   # c_n ~ n^{-p} R^{-n}: remove the power-law factor
    x,y=tc(f,r,[n,n+step]); return (abs(x/y)*(mp.mpf(n)/(n+step))**p)**(mp.mpf(1)/step)
g=lambda w: w/mp.log(1+w) if w else mp.mpf(1)
print('radius (i)  ',mp.nstr(rad(g,.8,100,1,1),6),'expect 1')
print('radius (i) k=1',mp.nstr(rad(lambda w:w/(mp.log(1+w)+2j*mp.pi),.8,100,1,1),6),'expect 1')
print('radius (ii) ',mp.nstr(rad(lambda w:mp.sqrt(mp.cos(w)),1.3,100,2,1.5),6),'expect',mp.nstr(mp.pi/2,6))
print('radius (iii)',mp.nstr(rad(lambda w:mp.log(1+mp.exp(w)),2.6,100,2,1),6),'expect',mp.nstr(mp.pi,6))
print('(iv) |c_n|^(1/n), n=20,60,100 (tends to 0):',[mp.nstr(abs(tc(lambda w:mp.exp(mp.exp(w)),2,[n])[0])**(mp.mpf(1)/n),4) for n in (20,60,100)])
# boundary of (i): sum |G_n| = 1, slowly (tail ~ 1/log n)
G=[mp.mpf(1)]
for n in range(1,400): G.append(-sum(G[j]*(-1)**(n-j)/mp.mpf(n-j+1) for j in range(n)))
print('partial sum |G_n|, 1<=n<400:',mp.nstr(sum(abs(t) for t in G[1:]),8),'(<1)')
print('ALL ASSERTIONS PASSED')
