import numpy as np
x=np.linspace(0,1,200003)[1:-1]
# Example: f_n=sqrt((x-1/2)^2+1/n) -> |x-1/2|
for n in (10,1000,100000):
    s=(np.sqrt((x-.5)**2+1/n)-abs(x-.5)).max(); assert s<=n**-.5+1e-12
print('example: sup|f_n-|x-1/2|| <= 1/sqrt(n)')
# Main claim: sup|g_{c,n}-g_{c,m}| <= sup|f_n'-f_m'|, f_n=sum_{k<=n} sin(k x)/k^3 (derivatives converge uniformly)
def f(n,t): return sum(np.sin(k*t)/k**3 for k in range(1,n+1))
def df(n,t): return sum(np.cos(k*t)/k**2 for k in range(1,n+1))
def g(n,c,t):
    m=abs(t-c)>1e-6; r=np.full_like(t,df(n,c)); r[m]=(f(n,t[m])-f(n,c))/(t[m]-c); return r
t=x[::20]
for c in (.01,.37,.9):
    prev=1
    for n,m in ((5,10),(20,40),(80,160)):
        L=abs(g(n,c,t)-g(m,c,t)).max(); R=abs(df(n,t)-df(m,t)).max()
        # derivative sup is over (0,1): include the limiting value at 0
        R=max(R,abs(df(n,0.)-df(m,0.)))
        assert L<=R+1e-8 and L<prev; prev=L
        print('c=%.2f n=%d m=%d  sup|g_n-g_m|=%.5f <= sup|f_n\'-f_m\'|=%.5f'%(c,n,m,L,R))
    h=1e-4; q=(f(2000,c+h)-f(2000,c-h))/(2*h); assert abs(q-df(2000,c))<1e-3
print("difference quotient of f matches lim f_n'(c); ALL OK")
