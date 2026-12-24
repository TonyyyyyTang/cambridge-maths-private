Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/electromagnetism/sheet-1/qx08

transcription: ok (compared with page 1 of sheet-1.pdf, question 8; the sheet head prints no conventions).

## Solution
Put total charge +Q on the inner conductor (a<r<b), -Q on the outer (c<r<d), with no other charge.

By spherical symmetry E = E(r) e_r. In equilibrium E = 0 inside each conductor, so rho = eps0 div E = 0 there and charge lies only on the surfaces.
Gauss's law on a sphere of radius r, 4 pi r^2 E(r) = Q_enc(r)/eps0:
- r<a: nothing enclosed, E = 0. As E = 0 also in a<r<b, there is no charge on r=a.
- So all of +Q is on r=b, and for b<r<c, E = Q/(4 pi eps0 r^2).
- c<r<d: E = 0 forces Q_enc = 0, so r=c carries exactly -Q, leaving zero on r=d.
- r>d: Q_enc = Q - Q = 0, E = 0.

Each conductor is an equipotential, and the potential difference (inner minus outer) is
V = int_b^c E dr = (Q/(4 pi eps0)) (1/b - 1/c) = Q (c-b)/(4 pi eps0 b c) > 0.

C = Q/V, independent of Q.

Uniqueness: the spherically symmetric field solves the problem, and the field for given conductor charges is unique (sheet question 9), so assuming symmetry loses nothing.

## Final answer
C = 4 pi eps0 b c/(c-b); independent of a and d.
Limits: c-b = h -> 0 gives eps0 (4 pi b^2)/h (parallel plates); c -> infinity gives 4 pi eps0 b.

## Check output
```
C = -4*pi*b*c*epsilon_0/(b - c)
energy route agrees
limits agree
```
Confidence: very high.
