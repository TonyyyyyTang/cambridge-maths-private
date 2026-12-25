# IB/methods/sheet-1/qx23 — blind rework

## Derivation
Let ψ̂(k,y)=∫ψ(x,y)e^{−ikx}dx. Assuming ψ, ψ_x→0 as |x|→∞ fast enough to transform, ψ_xx→−k²ψ̂, so
ψ̂_yy = k²ψ̂, ψ̂(k,0)=f̂(k), ψ̂→0 as y→∞.
For k≠0, ψ̂=A(k)e^{−|k|y}+B(k)e^{|k|y}; decay forces B=0, and A=f̂. (k=0 is a single point and does not affect the inverse; the same formula holds there by continuity.) So ψ̂(k,y)=f̂(k)e^{−|k|y}.

For y>0 the inverse transform of e^{−|k|y} is
g(x)=(1/2π)[∫_0^∞e^{−k(y−ix)}dk+∫_0^∞e^{−k(y+ix)}dk]=(1/2π)[1/(y−ix)+1/(y+ix)]=(1/π) y/(x²+y²).
By the convolution theorem ψ=f*g:
ψ(x,y)=(y/π)∫_{−∞}^{∞} f(u)/((x−u)²+y²) du. ∎

Check of the boundary value: with u=x+yt, ψ=(1/π)∫f(x+yt)/(1+t²)dt → f(x) as y→0+ for bounded f continuous at x (dominated convergence); at a jump the limit is ½(f(x+)+f(x−)).

## Top-hat data
ψ=(ψ0 y/π)∫_{−a}^{a}du/((x−u)²+y²), so

ψ(x,y)=(ψ0/π)[arctan((x+a)/y) − arctan((x−a)/y)], y>0.

Equivalently ψ=ψ0θ/π, θ∈(0,π) being the angle subtended at (x,y) by the segment [−a,a]; level curves are circular arcs through (±a,0). For x²+y²>a² also ψ=(ψ0/π)arctan(2ay/(x²+y²−a²)); inside the semicircle add π to the arctan; on it ψ=ψ0/2.

## Sketch for fixed y>0 (take ψ0>0)
- Even in x, positive, and ψ_x=(ψ0y/π)·(−4ax)/{[(x+a)²+y²][(x−a)²+y²]}: a single hump, increasing for x<0, decreasing for x>0.
- Peak ψ(0,y)=(2ψ0/π)arctan(a/y), falling from ψ0 (y→0) like 2aψ0/(πy) for y≫a.
- Tails ψ~2aψ0y/(πx²). Area ∫ψdx=2aψ0 for every y.
- Small y: nearly the top hat with corners rounded, passing through about ψ0/2 at x=±a with slope ≈∓ψ0/(πy) and width O(y). Large y: broad low Lorentzian (2aψ0/π) y/(x²+y²).

Values of ψ/ψ0:

| y | x=0 | x=±a | x=±2a |
|---|---|---|---|
| 0+ | 1 | 1/2 | 0 |
| a/4 | 0.844 | 0.460 | 0.052 |
| a | 0.500 | 0.352 | 0.148 |
| 3a | 0.205 | 0.187 | 0.148 |

So curves for larger y are lower in the middle but (at first) higher outside |x|=a.

## Along x=±a
ψ(±a,y)=(ψ0/π)arctan(2a/y). It starts at ψ0/2 as y→0+ (the mean of the values ψ0 and 0 on either side of the jump) with slope −ψ0/(2πa); dψ/dy=−(2aψ0/π)/(y²+4a²)<0 increases to 0, so the curve is monotone decreasing and convex; it equals ψ0/4 at y=2a, and ψ~2aψ0/(πy) as y→∞. The two lines give the same curve.

## Final results
- ψ̂=f̂e^{−|k|y}; Poisson formula as stated.
- ψ=(ψ0/π)[arctan((x+a)/y)−arctan((x−a)/y)].
- ψ(±a,y)=(ψ0/π)arctan(2a/y), from ψ0/2 down to 0, tail 2aψ0/(πy).

## Statement remarks
None of substance: formula is for y>0, with y=0 as a limit; decay as y→∞ is needed for uniqueness (otherwise add cy).

## Check
Harmonicity (SymPy), kernel by quadrature, Poisson quadrature and Fourier-inversion integral versus the arctan form, limits on x=±a, monotonicity in |x|: ALL OK.

Confidence: high.
