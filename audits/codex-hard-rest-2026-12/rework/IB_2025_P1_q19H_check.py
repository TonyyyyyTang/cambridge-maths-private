import sympy as sp, random
G=dict(A='B',B='ACD',C='BDE',D='BCE',E='CDF',F='E'); S='ABCDEF'
P=sp.Matrix(6,6,lambda i,j: sp.Rational(1,len(G[S[i]])) if S[j] in G[S[i]] else 0)
pi=sp.Matrix([[sp.Rational(len(G[s]),14) for s in S]]); assert pi*P==pi
assert all(pi[i]*P[i,j]==pi[j]*P[j,i] for i in range(6) for j in range(6))
I=sp.eye(5); T=P[1:,1:]; k=(I-T).LUsolve(sp.ones(5,1)); print("return time",1+k[0]); assert 1+k[0]==14
# generating function of return to A before F : restrict to B,C,D,E
s=sp.symbols('s'); T=P[1:5,1:5]; r=P[1:5,0]
H=s*((sp.eye(4)-s*T).LUsolve(s*r))[0]
H=sp.simplify(H); p=H.subs(s,1); m=sp.diff(H,s).subs(s,1)
print("prob",p,"cond mean",sp.simplify(m/p)); assert p==sp.Rational(2,3) and sp.simplify(m/p)==sp.Rational(23,4)
random.seed(2); n=ok=tot=0
for _ in range(200000):
    x='B'; t=1
    while x not in 'AF': x=random.choice(G[x]); t+=1
    n+=1
    if x=='A': ok+=1; tot+=t
print("simulation",ok/n,tot/ok)
