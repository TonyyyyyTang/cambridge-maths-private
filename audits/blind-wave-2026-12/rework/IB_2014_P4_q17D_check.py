import mpmath as mp
mp.mp.dps=20
def cn(n,a): return (-1)**n*a*mp.sin(mp.pi*a)/(mp.pi*(a*a-n*n))
for a in (mp.mpf('.3'),mp.mpf('2.5'),mp.mpc(1.2,.7),mp.mpc(0,1.1)):
    for n in (-3,0,1,2):
        I=mp.quad(lambda t:mp.cos(a*t)*mp.expj(-n*t),mp.linspace(-mp.pi,mp.pi,5))/(2*mp.pi)
        assert abs(I-cn(n,a))<1e-14
    s=mp.nsum(lambda n:1/(n*n-a*a),[1,mp.inf]); assert abs(s-(1/(2*a*a)-mp.pi*mp.cot(mp.pi*a)/(2*a)))<1e-12
for a in (mp.mpf('.3'),mp.mpf('1.75'),mp.mpf('-2.2'),mp.mpf('2.5')):
    s=1/a**4+2*mp.nsum(lambda n:1/(n*n-a*a)**2,[1,mp.inf])
    F=mp.pi**2/(2*a*a*mp.sin(mp.pi*a)**2)+mp.pi*mp.cot(mp.pi*a)/(2*a**3)
    assert abs(s-F)<1e-12
print("alpha=5/2:",mp.nstr(s,15),"2pi^2/25 =",mp.nstr(2*mp.pi**2/25,15)); assert abs(s-2*mp.pi**2/25)<1e-12
print("all checks passed")
