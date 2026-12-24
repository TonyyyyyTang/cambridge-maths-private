Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/electromagnetism/sheet-1/qx11

transcription: ok (compared with page 2 of sheet-1.pdf, question 11; no conventions printed at the sheet head).

## (a)
Phi(x) = (1/4 pi eps0) int_V rho(x')/|x-x'| d^3x', the solution of -lap Phi = rho/eps0 vanishing at infinity.
Take the origin in or near V and let |x'| <= R on V, r = |x| >= 3R.
|x-x'|^2 = r^2 (1+u), u = -2 x.x'/r^2 + |x'|^2/r^2, |u| <= 2/3 + 1/9 = 7/9 < 1.
(1+u)^(-1/2) = 1 - u/2 + 3u^2/8 + O(u^3), uniformly for |u| <= 7/9, and u = O(R/r). Collecting powers of 1/r:
- order 0: 1
- order 1: x.x'/r^2
- order 2: -|x'|^2/(2r^2) + (3/8) 4 (x.x')^2/r^4 = [3(x.x')^2 - r^2|x'|^2]/(2r^4)
- the rest is O(R^3/r^3) uniformly in x'.
Hence 1/|x-x'| = 1/r + x.x'/r^3 + (1/2) x_i x_j (3x'_i x'_j - |x'|^2 delta_ij)/r^5 + O(R^3/r^4), using r^2 = x_i x_j delta_ij.
Multiply by rho and integrate over V (the uniform remainder integrates to at most const * R^3 r^-4 int|rho|):
Q = int rho, p = int rho x', Q_ij = int rho (3x'_i x'_j - |x'|^2 delta_ij). This gives the stated form. Q_ij is symmetric and traceless.

## (b) Point charges: Q = sum q_a, p = sum q_a x_a, Q_ij = sum q_a(3 x_i x_j - |x|^2 delta_ij)
(i) Origin at +q: only -q at (d,0,0) contributes. Q=0, p = (-qd,0,0), Q_ij = -q d^2 diag(2,-1,-1) = q d^2 diag(-2,1,1).
(p is origin independent since Q=0; Q_ij is not, since p != 0; e.g. it vanishes about the midpoint.)

(ii) +q at (0,0,0),(d,d,0); -q at (d,0,0),(0,d,0). Q=0; p = q(d,d,0)-q(d,0,0)-q(0,d,0) = 0.
sum q|x|^2 = 2qd^2 - 2qd^2 = 0; sum q x^2 = qd^2-qd^2 = 0, same for y^2; sum q xy = q d^2; z=0.
So Q_12 = Q_21 = 3 q d^2, all others 0. Independent of origin (Q=0, p=0). Swapping the charges changes the sign. Along the diagonals: diag(3,-3,0) q d^2.

(iii) charge q(-1)^(i+j+k) at d(i,j,k), i,j,k in {0,1}. Any sum of a monomial of degree <= 2 factorises over the coordinates, and at least one coordinate is absent, giving the factor sum_{k=0,1}(-1)^k = 0. (x^2: y absent; xy: z absent.) So Q=0, p=0, Q_ij=0, about any origin. The leading term is the octupole, sum q xyz = -q d^3 != 0.

## Final answers
(i) Q=0, p=-qd e_x, Q_ij=qd^2 diag(-2,1,1) about the +q charge.
(ii) Q=0, p=0, Q_12=Q_21=3qd^2 only (sign set by labelling).
(iii) Q=0, p=0, Q_ij=0.

## Check output
```
(a) first three terms agree
i (0, [-d*q, 0, 0], Matrix([
[-2*d**2*q,      0,      0],
[        0, d**2*q,      0],
[        0,      0, d**2*q]]))
   about general origin a: (0, [-d*q, 0, 0], Matrix([
[4*a1*d*q - 2*d**2*q,           3*a2*d*q,           3*a3*d*q],
[           3*a2*d*q, -2*a1*d*q + d**2*q,                  0],
[           3*a3*d*q,                  0, -2*a1*d*q + d**2*q]]))
ii (0, [0, 0, 0], Matrix([
[       0, 3*d**2*q, 0],
[3*d**2*q,        0, 0],
[       0,        0, 0]]))
   about general origin a: (0, [0, 0, 0], Matrix([
[       0, 3*d**2*q, 0],
[3*d**2*q,        0, 0],
[       0,        0, 0]]))
iii (0, [0, 0, 0], Matrix([
[0, 0, 0],
[0, 0, 0],
[0, 0, 0]]))
   about general origin a: (0, [0, 0, 0], Matrix([
[0, 0, 0],
[0, 0, 0],
[0, 0, 0]]))
i error exponent 3.9999773
ii error exponent 3.9947208
iii error exponent 4.0020444
```
Truncation error after the quadrupole term falls as r^-4 in all three cases, as claimed.
Confidence: very high.
