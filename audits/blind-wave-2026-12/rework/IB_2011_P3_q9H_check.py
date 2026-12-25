import numpy as np, sympy as sp
# Transient example chain (state 3 absorbing), exact rational arithmetic, i=0.
P=sp.Matrix([[sp.Rational(1,5),sp.Rational(2,5),sp.Rational(1,5),sp.Rational(1,5)],
             [sp.Rational(1,2),0,sp.Rational(1,4),sp.Rational(1,4)],
             [sp.Rational(1,3),sp.Rational(1,3),0,sp.Rational(1,3)],[0,0,0,1]])
Q=np.array(P.tolist(),float)
def atleast(k,N=400):
    # d[c,x]=P(c visits to 0 among times 1..n, capped at k, X_n=x): no use of strong Markov
    d=np.zeros((k+1,4)); d[0,0]=1
    for _ in range(N):
        e=d@Q; new=e.copy(); new[:,0]=0
        for c in range(k+1): new[min(c+1,k),0]+=e[c,0]
        d=new
    return d[k].sum()
h1,h2=sp.symbols('h1 h2')
s=sp.solve([h1-P[1,0]-P[1,2]*h2,h2-P[2,0]-P[2,1]*h1],[h1,h2]); f=P[0,0]+P[0,1]*s[h1]+P[0,2]*s[h2]
print('f =',f,float(f))
for k in range(1,7):
    a=atleast(k); print(k,a,float(f)**k); assert abs(a-float(f)**k)<1e-12
print('Counting time 0 as a visit: P(>=2 visits)=',float(f),'but [P(>=1)]^2 = 1: identity needs n>=1')
print('OK')
