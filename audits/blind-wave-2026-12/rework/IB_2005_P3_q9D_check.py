from sympy import Matrix, Rational as Q, zeros
from math import gcd
a,b,c,d=Q(1,4),Q(1,3),Q(1,2),Q(1,6)
P=Matrix([[0,a,a,0,0,a,a],[0,0,0,0,0,0,1],[0,0,0,b,0,b,b],[c,0,0,0,0,c,0],[d,d,d,d,0,d,d],[0,0,0,0,0,1,0],[0,1,0,0,0,0,0]])
assert all(sum(P[i,:])==1 for i in range(7))
pw=[Matrix.eye(7)]
for _ in range(42): pw.append(pw[-1]*P)
R=[[any(M[i,j]>0 for M in pw) for j in range(7)] for i in range(7)]
seen=set()
for i in range(7):
    if i in seen: continue
    C=[j for j in range(7) if R[i][j] and R[j][i]]; seen|=set(C)
    closed=all(P[u,v]==0 for u in C for v in range(7) if v not in C)
    per=set()
    for u in C:
        g=0
        for m in range(1,43):
            if pw[m][u,u]>0: g=gcd(g,m)
        per.add(g)
    print([u+1 for u in C],"closed" if closed else "open","period",per,"(0 = no return possible)")
