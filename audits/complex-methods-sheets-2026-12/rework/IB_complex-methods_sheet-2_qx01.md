Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-2/qx01

**Transcription: ok.** Compared word for word with printed page 1, question 1 (rendered at 150 dpi). The sheet head has no convention affecting this question.

## Solution

A function analytic in |z|<R has a Taylor series about 0 converging there (Taylor's theorem). If the radius were larger than the distance to a point where f has no analytic continuation, the sum would supply one; so the radius is exactly the distance to the nearest such singularity.

**(i)** log(1+z) = z(1 - z/2 + z²/3 - ...), so z/log(1+z) = [1 - (z/2 - z²/3 + ...)]^{-1} = **1 + z/2** - z²/12 + ...
Principal log(1+z) is analytic in |z|<1 and vanishes only where 1+z = 1, i.e. z=0, a simple zero, so the singularity at 0 is removable (value 1). At z=-1 there is a branch point: near it f = z/log(1+z) is not analytic (f' ~ 1/((1+z) log²(1+z)) is unbounded). Radius 1: converges for |z|<1.

**(ii)** cos z = 1+u, u = -z²/2 + z⁴/24 - ...; (1+u)^{1/2} = 1 + u/2 - u²/8 + ...
z²: -1/4. z⁴: 1/48 - 1/32 = -1/96. So (cos z)^{1/2} - 1 = **-z²/4 - z⁴/96** + ...
Re cos(x+iy) = cos x cosh y > 0 for |x|<π/2, so cos z avoids the cut (-∞,0] in |z|<π/2 and the principal root is analytic there. At z=±π/2 cos has a simple zero, a square-root branch point (derivative unbounded). Radius π/2: |z|<π/2.

**(iii)** 1+e^z = 2(1 + z/2 + z²/4 + ...), so log(1+e^z) = **log 2 + z/2** + z²/8 + ...
1+e^z ∈ (-∞,0] needs e^z real and ≤ -1, so Im z is an odd multiple of π, impossible in |z|<π. Hence analytic there. At z=±iπ, 1+e^z=0: log branch points (derivative e^z/(1+e^z) has a pole). Radius π: |z|<π.

**(iv)** e^{e^z} = e·e^{z+z²/2+...} = **e + e z** + e z² + ... Entire, so it converges for all z.

**Boundary (beyond what is normally expected).** (i) z/log(1+z) = ∫₀¹(1+z)^s ds, so c_n = ∫₀¹ C(s,n) ds, and Σ_{n≥1}|C(s,n)| = 1 for 0<s<1; the series in fact converges absolutely on |z|=1 too. (ii) cos z = (1-4z²/π²)h(z), h analytic and nonzero in |z|<3π/2; (1-w)^{1/2} has absolutely summable coefficients, so it converges on |z|=π/2 too. (iii) log(1+e^z) = log(1+z²/π²) + (analytic in |z|<3π); converges on |z|=π except at z=±iπ. An answer giving the open discs is the standard one.

**Other branches.**
(i) log(1+z) → log(1+z)+2πik, k≠0. The denominator no longer vanishes at 0: with L=2πik,
z/(L+z-...) = z/L - z²/L² + ... = **-i z/(2πk) + z²/(4π²k²)** + ...
The denominator has no zero in |z|<1 since |Im log(1+z)|<π/2 there. Radius still 1.
(ii) The other root is -(cos z)^{1/2}: series **-2 + z²/4** + ... (then + z⁴/96). Radius still π/2.
(iii) Only the constant changes: **log 2 + 2πik + z/2** + ... Radius still π.
(iv) e^{e^z} is single valued: no change.

## Final answers
(i) 1, 1/2; |z|<1. (ii) -1/4 (z²), -1/96 (z⁴); |z|<π/2. (iii) log 2, 1/2; |z|<π. (iv) e, e; all z.
Other branches: (i) 1/(2πik) (z), 1/(4π²k²) (z²); (ii) -2, 1/4 (z²); (iii) log 2+2πik, 1/2; (iv) unchanged; radii unchanged.

## Check output
```
(i) [1, 1/2, -1/12, 1/24]
(ii) [0, 0, -1/4, 0, -1/96]
(iii) [log(2), 1/2, 1/8]
(iv) [E, E, E]
(i) branch k: [0, -I/(2*pi*k), 1/(4*pi**2*k**2)]
(ii) other root: [-2, 0, 1/4]
radius (i)   1.00304 expect 1
radius (i) k=1 1.00191 expect 1
radius (ii)  1.57085 expect 1.5708
radius (iii) 3.14159 expect 3.14159
(iv) |c_n|^(1/n), n=20,60,100 (tends to 0): ['0.6139', '0.4383', '0.3814']
partial sum |G_n|, 1<=n<400: 0.85441859 (<1)
ALL ASSERTIONS PASSED
```

Confidence: very high.
