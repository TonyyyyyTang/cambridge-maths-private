Blind audit rework (Claude Opus 5.5 fresh auditor subagent, 2026-12-16).

# IB/topology/sheet-2/qx01

## Transcription
transcription: ok. Rendered private/raw/sheets/IB/analysis-and-topology/2021-22/sheet-2.pdf page 1 at 150 dpi;
question 8 matches the packet word for word, including the printed single word "emptyset", "Y = X \ {x}",
"Is the space (X,\tau) metrizable?" and "Identify the convergent sequences in X and the continuous functions X \to R."

## Solution
Convention: "countable" means finite or countably infinite. Facts used: a subset of a countable set is countable; a
countable union of countable sets is countable (in particular a union of two); X uncountable and Y=X\setminus\{x\}
imply Y uncountable (else X=Y\cup\{x\} would be countable).

So \tau=\{\emptyset\}\cup\{U\subseteq X : X\setminus U \text{ countable}\}; the closed sets are X and the countable
subsets of X.

### (a) \tau is a topology
- \emptyset\in\tau by definition; X\in\tau since X\setminus X=\emptyset is countable.
- Unions: let U_i\in\tau (i\in I). If every U_i=\emptyset the union is \emptyset\in\tau. Otherwise pick j with
  U_j\ne\emptyset, so X\setminus U_j is countable; then X\setminus\bigcup_i U_i\subseteq X\setminus U_j is countable,
  so \bigcup_i U_i\in\tau.
- Finite intersections: for U,V\in\tau, if U or V is empty then U\cap V=\emptyset\in\tau; otherwise
  X\setminus(U\cap V)=(X\setminus U)\cup(X\setminus V) is a union of two countable sets, so countable. Induction gives
  all finite intersections.
(Note \emptyset must be included explicitly: its complement X is uncountable.)

### (b) Y is dense
\overline Y is a closed set containing Y. Closed sets are X or countable; Y is uncountable, so \overline Y=X.
Equivalently every nonempty open U meets Y: X\setminus U is countable, so U is uncountable and U\not\subseteq\{x\}.

### (c) No sequence in Y converges to x
Let (y_n) be a sequence in Y. C=\{y_n : n\in\mathbb N\} is countable and x\notin C. So U=X\setminus C is open, contains
x, and contains no y_n. Hence y_n\not\to x.

### (d) Not metrizable
Two independent reasons.
1. In a metric space, a point of the closure of a set A is the limit of a sequence in A: if z\in\overline A, every
   ball B(z,1/n) is an open set containing z, so it meets A (otherwise X\setminus B(z,1/n) would be a closed set
   containing A but not z); choose a_n\in A\cap B(z,1/n), then d(a_n,z)<1/n\to0. By (b),(c), x\in\overline Y but no
   sequence of Y converges to x, so no metric induces \tau.
2. Any two nonempty open sets U,V meet: X\setminus(U\cap V) is countable while X is uncountable. So (X,\tau) is not
   Hausdorff (X has at least two points), whereas a metric space is Hausdorff (balls of radius d(p,q)/2 separate p\ne q).

### (e) Convergent sequences: exactly the eventually constant ones
Claim: x_n\to z iff there is N with x_n=z for all n\ge N.
- If x_n=z for n\ge N, any open U\ni z contains x_n for n\ge N, so x_n\to z.
- Conversely suppose x_n\to z. Let C=\{x_n : x_n\ne z\}, countable with z\notin C. Then U=X\setminus C is an open
  neighbourhood of z, so there is N with x_n\in U for n\ge N, i.e. x_n\notin C, i.e. x_n=z for n\ge N.
Consequently limits are unique (an eventually-z sequence is not eventually-w for w\ne z), even though the space is not
Hausdorff. (This also recovers (c).)

### (f) Continuous functions X\to\mathbb R: exactly the constants
Constants are continuous (preimages are \emptyset or X). Conversely let f:X\to\mathbb R be continuous and suppose
f(a)\ne f(b). Put r=|f(a)-f(b)|/2>0. The intervals I=(f(a)-r,f(a)+r) and J=(f(b)-r,f(b)+r) are disjoint open subsets
of R, so f^{-1}(I)\ni a and f^{-1}(J)\ni b are disjoint nonempty open subsets of X, contradicting (d)2. So f is
constant. (The same argument shows every continuous map from X to any Hausdorff space is constant.)

## Final answers
- \tau is a topology (the co-countable topology).
- Y is dense; no sequence in Y converges to x.
- (X,\tau) is not metrizable (sequence/closure failure; also not Hausdorff).
- Convergent sequences: precisely the eventually constant sequences, x_n\to z iff x_n=z for all large n.
- Continuous f:X\to R: precisely the constant functions.

## Check output (python3 IB_topology_sheet-2_qx01_check.py)
```
unions / finite intersections of opens stay open: ok (5000 random families)
any two nonempty opens intersect: ok
U = X minus {x_n != x} is an open nbhd of x containing exactly the terms equal to x: ok
```
(Model check on finite/cofinite subsets of R only; the proof above is the substance.)

## Confidence
Very high.
