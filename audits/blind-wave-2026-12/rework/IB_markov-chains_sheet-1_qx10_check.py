import math, random
from fractions import Fraction as F
K,L=6,8
V={}          # grid vertex -> regular honeycomb position
s=math.sqrt(3)/2
for k in range(-K,K+1):
  for l in range(-L,L+1):
    V[(8*k,4*l)]=(3*k,2*l*s); V[(8*k+1,4*l+2)]=(3*k+.5,(2*l+1)*s)
    V[(8*k+4,4*l+2)]=(3*k+1.5,(2*l+1)*s); V[(8*k+5,4*l)]=(3*k+2,2*l*s)
paths=[]
for k in range(-K,K+1):
  for l in range(-L,L+1):
    x,y=8*k,4*l
    paths+=[[(x,y),(x,y+1),(x+1,y+1),(x+1,y+2)],[(x+1,y+2),(x+1,y+3),(x,y+3),(x,y+4)],
            [(x+5,y),(x+5,y+1),(x+4,y+1),(x+4,y+2)],[(x+4,y+2),(x+4,y+3),(x+5,y+3),(x+5,y+4)],
            [(x+1,y+2),(x+2,y+2),(x+3,y+2),(x+4,y+2)],[(x+5,y),(x+6,y),(x+7,y),(x+8,y)]]
paths=[p for p in paths if p[0] in V and p[3] in V]
inner=[q for p in paths for q in p[1:3]]
assert len(inner)==len(set(inner)) and not set(inner)&set(V)         # paths internally disjoint
for p in paths:
    assert all(abs(a[0]-b[0])+abs(a[1]-b[1])==1 for a,b in zip(p,p[1:]))   # grid edges
E={frozenset((p[0],p[3])) for p in paths}
vs=list(V); U=set()
for i,a in enumerate(vs):
    for b in vs[i+1:]:
        if abs(math.dist(V[a],V[b])-1)<1e-9: U.add(frozenset((a,b)))
assert E==U                    # adjacency = unit distance in the regular honeycomb
deg={}
for e in E:
    for v in e: deg[v]=deg.get(v,0)+1
interior=[v for v in V if abs(v[0])<8*K-8 and abs(v[1])<4*L-8]; assert all(deg[v]==3 for v in interior)
# next distinct honeycomb vertex: solve star with 3 legs length 3 exactly: h = P(leg 1 end first)
import sympy as sp
h=sp.symbols('c a1 a2 b1 b2 d1 d2'); c,a1,a2,b1,b2,d1,d2=h
sol=sp.solve([c-(a1+b1+d1)/3,a1-(c+a2)/2,a2-(a1+1)/2,b1-(c+b2)/2,b2-b1/2,d1-(c+d2)/2,d2-d1/2],h)
assert sol[c]==sp.Rational(1,3)
# brick wall is honeycomb: map (x,y) with vertical edges iff x+y even -> all vertices degree 3, faces 6-cycles
def nb(v):
    x,y=v; return {(x-1,y),(x+1,y),(x,y+1) if (x+y)%2==0 else (x,y-1)}
for x in range(-6,7):
  for y in range(-6,7):
    assert all((x,y) in nb(w) for w in nb((x,y)))
# isomorphism by breadth-first spheres vs geometric honeycomb: 1,3,6,9,12,...
def spheres(nbf,o,R):
    seen={o};fr=[o];out=[1]
    for _ in range(R):
        fr=list({w for v in fr for w in nbf(v)}-seen);seen|=set(fr);out.append(len(fr))
    return out
adj={}
for e in E:
    a,b=tuple(e); adj.setdefault(a,set()).add(b); adj.setdefault(b,set()).add(a)
s1=spheres(nb,(0,0),10); s2=spheres(lambda v:adj[v],(0,0),10); assert s1==s2
print("embedding = honeycomb, legs of length 3 disjoint, exit prob 1/3; spheres",s1)
