# exact rational test of the plane criterion used to choose c
from fractions import Fraction as Q
import random
random.seed(1)
sub=lambda p,q:[a-b for a,b in zip(p,q)]
dot=lambda p,q:sum(a*b for a,b in zip(p,q))
cr=lambda p,q:[p[1]*q[2]-p[2]*q[1],p[2]*q[0]-p[0]*q[2],p[0]*q[1]-p[1]*q[0]]
online=lambda p,l:cr(sub(p,l[0]),l[1])==[0,0,0]
inplane=lambda c,a,l:dot(sub(c,a),cr(l[1],sub(a,l[0])))==0
def meets(a,c,l):   # does the closed segment [a,c] meet the line l ?
    e=sub(c,a); n=cr(e,l[1]); w=sub(l[0],a)
    if n==[0,0,0]: return online(a,l)
    if dot(w,n)!=0: return False
    s=Q(dot(cr(w,l[1]),n),dot(n,n)); return 0<=s<=1
R=lambda k=4:[random.randint(-k,k) for _ in range(3)]
blocked=used=bad=0
for _ in range(3000):
    a,b=R(),R(); L=[]
    for _ in range(4):
        d=R()
        if d!=[0,0,0]: L.append((R(),d))
    # one line through the midpoint of [a,b] so that the direct segment is usually blocked
    d=R()
    if d!=[0,0,0]: L.append(([Q(p+q,2) for p,q in zip(a,b)],d))
    if any(online(a,l) or online(b,l) for l in L): continue
    used+=1; blocked+=any(meets(a,b,l) for l in L)
    while True:
        c=R(9)
        if not any(inplane(c,a,l) or inplane(c,b,l) for l in L): break
    bad+=any(online(c,l) or meets(a,c,l) or meets(c,b,l) for l in L)
print("configurations",used,"direct segment blocked in",blocked,"failures of the chosen c:",bad)
assert bad==0 and blocked>1000
