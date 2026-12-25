import mpmath as mp, math
mp.mp.dps=30
# hint identity and Abel limit, a_n=(-1)^n/(n+1), sum = log 2
def a(n): return mp.mpf((-1)**n)/(n+1)
for x in (mp.mpf('0.3'),mp.mpf('-0.7'),mp.mpf('0.9')):
    s=mp.mpf(0);L=mp.mpf(0);R=mp.mpf(0)
    for n in range(1500):
        s+=a(n);L+=a(n)*x**n;R+=s*x**n
    assert abs(L-(1-x)*R)<1e-20
    assert abs(L-mp.log(1+x)/x)<1e-20
print("hint identity ok; f(1-)=",mp.nstr(mp.log(2-mp.mpf('1e-9')),12),"log2=",mp.nstr(mp.log(2),12))
# uniform tail bound |sum_{m}^{n} a_k x^k| <= sup|A_k| on [0,1]
A=0;sup=0
for k in range(50,400): A+=(-1)**k/(k+1); sup=max(sup,abs(A))
mx=0
for i in range(0,201):
    x=i/200; t=0
    for k in range(50,400):
        t+=(-1)**k/(k+1)*x**k; mx=max(mx,abs(t))
print("max partial tail on [0,1]",mx,"<= sup|A_k|",sup); assert mx<=sup+1e-15
# counterexample a_n=1/n^2: quotient unbounded, like log(1/(1-x))+1
for e in range(1,9):
    h=mp.mpf(10)**(-e); q=(mp.zeta(2)-mp.polylog(2,1-h))/h
    print(e,mp.nstr(q,10),mp.nstr(q-mp.log(1/h),8))
assert q>19
