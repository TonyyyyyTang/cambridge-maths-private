# Blind rework: IB/methods/sheet-4/qx26

Original page inspected: the transcription is faithful, but the statement needs two readings made explicit.
1. **Boundary conditions.** For the functional as printed the argument needs [p eta y']_a^b = 0 for all admissible y, eta. This holds for y=0 or y'=0 at each end, for p=0 at an end (y,y' bounded), and for periodic conditions. It does NOT hold for Robin conditions alpha y+beta y'=0, alpha beta != 0 (see the end).
2. **"Minimise" means "make stationary".** (i) has infinitely many eigenfunctions; only the lowest one is a true minimiser, the others are stationary points (saddles).

Setting: p in C^1, q,w continuous, p>0 and w>0 except possibly at isolated points/ends, y real, C^2, not identically 0; S = the linear space of functions satisfying the boundary conditions; constant c>0. Write
 A(u,v)=int(p u'v'+q u v)dx, B(u,v)=int w u v dx, F[y]=A(y,y), G[y]=B(y,y)>0, Q=F/G. A, B are symmetric.

**Key identity.** For y, eta in S, by parts:
 A(y,eta) = [p eta y']_a^b - int eta((py')'-qy)dx = - int eta((py')'-qy)dx.      (*)

## (i) <=> (iii)
F[y+e eta]=F+2eA(y,eta)+e^2F[eta], similarly G, so
 d/de Q[y+e eta]|_{e=0} = (2/G[y]) (A(y,eta) - Q[y]B(y,eta)) = -(2/G[y]) int eta {(py')'-qy+Q[y]wy} dx.   (**)
- If Q is stationary (in particular minimal) at y, this vanishes for every eta in S, in particular every smooth eta vanishing near a and b; by the fundamental lemma (py')'-qy = -Q[y]wy, i.e. (i) with lambda=Q[y].
- If (i) holds with some lambda, put eta=y in (*): F[y]=lambda G[y], so lambda=Q[y]; then the brace in (**) is zero and Q is stationary at y.

So **the stationary points of Q are exactly the eigenfunctions and the stationary value is Q[y]=lambda**, the eigenvalue. This is the last claim.

## (ii) <=> (iii)
Q[ky]=Q[y] for k != 0. Any y can be scaled to G=c, and on {G=c} we have F=cQ. So y minimises F subject to G=c iff y minimises Q and is normalised to G=c; every minimiser of Q rescales to one of (ii).
The same holds for stationary points. If y (G[y]=c) and eta in S, the curve y_e=(y+e eta)(c/G[y+e eta])^{1/2} lies in the constraint set and F[y_e]=cQ[y+e eta]; so stationarity of F on the constraint implies that of Q. Conversely for any smooth curve y_e in the constraint set F[y_e]=cQ[y_e], whose derivative at e=0 vanishes if Q is stationary at y.
(Lagrange form: delta(F-lambda G)=0 is the Euler-Lagrange equation 2qy-2lambda wy-(2py')'=0, which is (i); the multiplier is the eigenvalue. The scaling argument above proves the multiplier rule here.)

Hence (i),(ii),(iii) are equivalent as stationary problems.

## Actual minimum
Let lambda_0<=lambda_1<=... be the eigenvalues with B-orthonormal eigenfunctions y_n (regular problem, w>0; completeness is the standard SL theorem). For y in S, y=sum c_n y_n, G[y]=sum c_n^2; by (*) with the roles exchanged the coefficient of -((py')'-qy)/w is A(y,y_n)=lambda_n c_n, so by Parseval F[y]=sum lambda_n c_n^2. Thus
 Q[y] - lambda_0 = sum(lambda_n-lambda_0)c_n^2 / sum c_n^2 >= 0,
with equality iff y is an eigenfunction for lambda_0. So the minimum of Q is lambda_0; if y is B-orthogonal to y_0..y_{k-1}, min Q=lambda_k. For lambda_n>lambda_0, Q[y_n+e y_0]<lambda_n, so y_n is stationary but not a minimum.
Since Q is stationary, an O(e) error in a trial function gives an O(e^2) error in lambda, which is why Q is useful for estimates; any trial function gives an upper bound for lambda_0.

## Robin conditions
If y'(a)=h_a y(a), y'(b)=-h_b y(b), (*) has the extra term [p eta y'] = -(p h_b eta y)(b) - (p h_a eta y)(a). The equivalence is recovered by replacing F by F + p(b)h_b y(b)^2 + p(a)h_a y(a)^2 (= -int y((py')'-qy)dx). Without this it is false: p=w=1,q=0 on [0,1], y'(0)=0, y'(1)=-y(1) has lambda_0=0.7402 (k tan k=1), but the admissible y=1 for x<1-d, y=1-A(x-1+d)^2 for x>1-d, A=1/(2d+d^2), has Q ~ d/3 -> 0. (y is C^1; smoothing it changes nothing.)

## Final results
- Stationary y of (ii) or (iii) <=> eigenfunctions of (i), with lambda = Q[y] = Lagrange multiplier.
- Stationary values of Q are the eigenvalues; the minimum is the lowest eigenvalue.
- Valid when [p y eta']=0 at the ends (Dirichlet, Neumann, singular p=0, periodic); Robin needs an added boundary term.

## Check output
```
ODE eigenvalues    [10.776410382918032, 44.73254790535791, 100.45826758561417]
stationary Q       [ 10.7764166   44.73257783 100.45833245]
first eigenfunction minimises Q; second is a saddle
Robin lowest eigenvalue 0.740173884394923
Q of admissible trial functions [0.11379800853485063, 0.0303292237235188, 0.00330035764490637, 0.00033300036076145203]
ALL PASS
```

## Confidence
High on the mathematics, given the two readings stated at the top.
