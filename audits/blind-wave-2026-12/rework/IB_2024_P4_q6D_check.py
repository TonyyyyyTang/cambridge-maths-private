from mpmath import mp, mpf, quad, exp, sin, cos, log, sqrt, diff
mp.dps = 25
def I_N(F,N): return sum(F((n+mpf(1)/2)/N) for n in range(N))/N
f = lambda x: exp(x)*cos(3*x); If = quad(f,[0,1]); lim = (diff(f,1)-diff(f,0))/24
g = lambda x: exp(x)/(1+x); F = lambda x: g(x)/sqrt(x)
IF = quad(lambda t: 2*g(t*t),[0,1])
assert abs(IF - quad(F,[0,1])) < 1e-8     # the substitution itself
def J_N(N):
    s = mpf(0)
    for n in range(N):
        y = ((2*n+1)/mpf(2*N))**2; s += sqrt(y)*F(y)
    return 2*s/N
lj = diff(g,1)/6
for N in (20,40,80,160):
    print(N, 'N^2(I-I_N)=',mp.nstr(N*N*(If-I_N(f,N)),8),' N^2(I-J_N)=',mp.nstr(N*N*(IF-J_N(N)),8),
          ' sqrt(N)(I-I_N) on singular f=',mp.nstr(sqrt(N)*(IF-I_N(F,N)),6))
print('predicted limits', mp.nstr(lim,8), mp.nstr(lj,8))
assert abs(160**2*(If-I_N(f,160))-lim) < 1e-3 and abs(160**2*(IF-J_N(160))-lj) < 1e-3
print('PASS')
