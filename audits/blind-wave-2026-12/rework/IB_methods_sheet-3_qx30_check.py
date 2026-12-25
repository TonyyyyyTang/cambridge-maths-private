import cmath, math, random
def direct(a):
    N=len(a); ops=0; out=[]
    for k in range(N):
        t=[cmath.exp(-2j*cmath.pi*j*k/N)*a[j] for j in range(N)]; ops+=N
        s=t[0]
        for v in t[1:]: s+=v; ops+=1
        out.append(s)
    return out,ops
def fft(a,half,base):
    """half: compute w^k O_k once and reuse it with sign -; base: cost charged to DFT_1"""
    N=len(a)
    if N==1: return list(a),base
    E,c1=fft(a[::2],half,base); O,c2=fft(a[1::2],half,base); ops=c1+c2; M=N//2; X=[0]*N
    if half:
        for k in range(M):
            t=cmath.exp(-2j*cmath.pi*k/N)*O[k]; ops+=1
            X[k]=E[k]+t; X[k+M]=E[k]-t; ops+=2
    else:
        for k in range(N):
            X[k]=E[k%M]+cmath.exp(-2j*cmath.pi*k/N)*O[k%M]; ops+=2
    return X,ops
print("   N  direct  T=2Nm+N  2Nm  butterfly 3Nm/2")
for m in range(0,9):
    N=2**m; a=[complex(random.gauss(0,1),random.gauss(0,1)) for _ in range(N)]
    d,c=direct(a); X,t1=fft(a,False,1); Y,t0=fft(a,False,0); Z,tb=fft(a,True,0)
    assert max(max(abs(p-q),abs(p-r)) for p,q,r in zip(d,X,Z))<1e-8
    assert c==2*N*N-N and t1==2*N*m+N and t0==2*N*m and 2*tb==3*N*m
    print("%4d %7d %7d %6d %6d"%(N,c,t1,t0,tb))
print("all outputs agree with direct DFT; all counts as claimed")
