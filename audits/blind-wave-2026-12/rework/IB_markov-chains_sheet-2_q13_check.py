import itertools
from fractions import Fraction as Fr
def chain(al):
    n=len(al); st=list(itertools.permutations(range(n)))
    def step(d):
        e=dict.fromkeys(st,Fr(0))
        for s,q in d.items():
            if q:
                for i in range(n): e[(i,)+tuple(x for x in s if x!=i)]+=q*al[i]
        return e
    return st,step
def pi(s,al):
    r=Fr(1); p=Fr(1)
    for i in s: p*=al[i]/r; r-=al[i]
    return p
al=[Fr(1,2),Fr(1,3),Fr(1,6)]; st,step=chain(al)
for s0 in st:
    d={s:Fr(int(s==s0)) for s in st}
    for N in range(1,25):
        d=step(d); I=int(s0.index(1)<s0.index(2))
        assert d[(0,1,2)]==al[0]*al[1]*(1-al[0]**(N-1))/(1-al[0])+al[0]**N*I
print('n=3 exact law matches; limit',al[0]*al[1]/(1-al[0]),'after 24 choices',float(d[(0,1,2)]))
for al in([Fr(1,2),Fr(1,3),Fr(1,6)],[Fr(1,10),Fr(2,10),Fr(3,10),Fr(4,10)],[Fr(k,15) for k in(5,1,4,2,3)]):
    st,step=chain(al); d={s:pi(s,al) for s in st}
    assert sum(d.values())==1 and step(d)==d
    for i,j in itertools.permutations(range(len(al)),2):
        assert sum(q for s,q in d.items() if s.index(i)<s.index(j))==al[i]/(al[i]+al[j])
    print('n =',len(al),': product formula stationary, precedence probabilities exact')
