"""Build the full maze graph and solve hitting times on it, without using the symmetry reduction."""
import sympy as sp, random
adj={('c',):[('i',k) for k in range(4)]}
for k in range(4):
    adj[('o',k)]=[('o',(k+1)%4),('o',(k-1)%4),('i',k)]
    adj[('i',k)]=[('i',(k+1)%4),('i',(k-1)%4),('o',k),('c',)]
C=('c',); S=('o',0)
def hit(states,nbrs,done):
    ix={s:n for n,s in enumerate(states)}
    A=sp.eye(len(states)); b=sp.ones(len(states),1)
    for s in states:
        N=nbrs(s)
        for t in N:
            if not done(t): A[ix[s],ix[t]]-=sp.Rational(1,len(N))
    x=A.LUsolve(b); return {s:x[ix[s]] for s in states}
r=hit([v for v in adj if v!=C],lambda v:adj[v],lambda v:v==C)
print("ordinary:",r[S],"from inner:",r[('i',0)]); assert r[S]==10 and r[('i',0)]==7
# directed edges (previous,current), plus the start (None,S)
E=[(None,S)]+[(u,v) for u in adj for v in adj[u] if u!=C and v!=C]
h=hit(E,lambda e:[(e[1],w) for w in adj[e[1]] if w!=e[0]],lambda e:e[1]==C)
print("intelligent:",h[(None,S)]); assert h[(None,S)]==sp.Rational(41,6)
cl={}
for (u,v),t in h.items():
    if u: cl.setdefault(u[0]+v[0],set()).add(t)
print("classes (prev,current):",cl)
assert cl=={'oo':{sp.Rational(13,2)},'oi':{sp.Rational(9,2)},'ii':{sp.Rational(21,4)},'io':{sp.Rational(15,2)}}
random.seed(1); tot=0; N=100000
for _ in range(N):
    p,v=None,S
    while v!=C: p,v=v,random.choice([w for w in adj[v] if w!=p]); tot+=1
print("simulation:",tot/N); assert abs(tot/N-41/6)<0.06
print("PASS")
