import mpmath as mp
mp.mp.dps=25
F=lambda a: mp.pi**4/(3*mp.sin(mp.pi*a)**2)*(3/mp.sin(mp.pi*a)**2-2)
def S(a): return mp.nsum(lambda n:1/(n+a)**4,[0,mp.inf])+mp.nsum(lambda n:1/(n-a)**4,[1,mp.inf])
for a in (mp.mpf('.3'),mp.mpf('-2.71'),mp.mpf('.5'),mp.mpc('.2','.7')):
    print(a, mp.nstr(S(a),15), mp.nstr(F(a),15)); assert abs(S(a)-F(a))<1e-15*abs(F(a))
assert abs(S(mp.mpf('.5'))-mp.pi**4/3)<1e-15
# contour integral itself: compare with residue sum and with the bound in (iii)
mp.mp.dps=15
a=mp.mpf('.3')
for N in (1,2,4):
    R=(2*N+.5)*mp.pi
    g=lambda z: mp.pi*mp.cot(z)/(z+mp.pi*a)**4
    c=[mp.mpc(-R,-R),mp.mpc(R,-R),mp.mpc(R,R),mp.mpc(-R,R),mp.mpc(-R,-R)]
    I=0
    for p,q in zip(c,c[1:]):
        pts=[p+(q-p)*mp.mpf(j)/(8*N) for j in range(8*N+1)]
        I+=mp.quad(g,pts)
    part=sum(1/(n+a)**4 for n in range(-2*N,2*N+1))
    res=2j*mp.pi*(part-F(a))/mp.pi**3
    bound=8*R*mp.pi*mp.coth(R)/(R-mp.pi*abs(a))**4
    print(N,mp.nstr(I,8),mp.nstr(res,8),"bound",mp.nstr(bound,5))
    assert abs(I-res)<1e-9 and abs(I)<=bound
print("PASS")
