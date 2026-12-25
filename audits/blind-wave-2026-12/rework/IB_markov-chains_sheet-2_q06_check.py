import numpy as np, random, math
random.seed(3)
def up(i,a): r=((i+1)/i)**a; return r/(1+r)
def hit(a,M):  # P_1(hit 0 before M) by tridiagonal elimination on h_i = p h_{i+1}+q h_{i-1}
    c=0.; # h_i = c_i h_{i-1}, h_M=0, sweep down
    for i in range(M-1,0,-1):
        p=up(i,a); c=(1-p)/(1-p*c)
    return c
zeta=lambda a:sum(j**-a for j in range(1,10**5))+(10**5)**(1-a)/(a-1)+.5*(10**5)**-a
for a in (1.5,2,3):
    h=hit(a,10**6); print(a,'escape prob',1-h,'1/zeta',1/zeta(a)); assert abs(1-h-1/zeta(a))<1e-3
print('6/pi^2 =',6/math.pi**2)
for a in (.3,.5,1):
    e=[1-hit(a,10**k) for k in (2,4,6)]; print(a,'P_1(M before 0), M=1e2,1e4,1e6:',e); assert e[0]>e[1]>e[2]
    assert abs(e[2]-1/sum(j**-a for j in range(1,10**6+1)))<1e-9
def zeros(a,T):
    x=z=0
    for _ in range(T):
        if x==0: x=1
        else: x+=1 if random.random()<up(x,a) else -1
        z+=x==0
    return z,x
for a in (.5,2):
    r=[zeros(a,20000) for _ in range(60)]; print(a,'mean visits to 0:',np.mean([z for z,_ in r]),'mean final X:',np.mean([x for _,x in r]))
print('ALL PASSED')
