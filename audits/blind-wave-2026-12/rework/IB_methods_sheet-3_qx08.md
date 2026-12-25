# IB/methods/sheet-3/qx08 — blind solution

## Setting up
Put the fence on the x-axis from (-a/2,0) to (a/2,0), and describe the flexible fencing by y(x) with y(±a/2)=0. Maximise
A[y] = ∫ y dx subject to L[y] = ∫ √(1+y'²) dx = ℓ (integrals over [-a/2,a/2]).

## Euler–Lagrange
Extremise ∫ F dx with F = y − λ√(1+y'²). The equation d/dx(∂F/∂y') = ∂F/∂y is

d/dx( −λ y'/√(1+y'²) ) = 1, so y'/√(1+y'²) = −(x−x₀)/λ.

(So the curvature is constant, of modulus 1/|λ|.) Solving, y' = ∓(x−x₀)/√(λ²−(x−x₀)²), and integrating,

(x−x₀)² + (y−y₀)² = λ².

The extremal is a circular arc. The end conditions give x₀=0. For positive area take λ=R>0 and the arc bulging away from the fence:

y = √(R²−x²) − √(R²−a²/4), with R>a/2.

## Fixing R
Let the arc subtend 2θ at its centre. Then a = 2R sinθ and ℓ = 2Rθ, so

**sinθ/θ = a/ℓ, R = ℓ/(2θ) = a/(2 sinθ).**

On (0,π/2), sinθ/θ is strictly decreasing (its derivative has the sign of θcosθ − sinθ = cosθ(θ−tanθ) < 0), from 1 down to 2/π. Since a<ℓ<πa/2 means 2/π < a/ℓ < 1, there is exactly one θ in (0,π/2). Thus the arc is less than a semicircle, y is a single-valued function of x and y' is finite at the ends: this is what the condition ℓ<πa/2 is for. (ℓ>a is needed for the fencing to span the fence with something to spare. At ℓ=πa/2 the arc is a semicircle with infinite end slope; for ℓ>πa/2 the answer is a major arc, not a graph.)

## Maximal area
Sector minus triangle:

**A_max = R²(θ − sinθ cosθ) = ½R(ℓ − a cosθ) = ½ℓR − ½a√(R²−a²/4).**

## It is a maximum
*Among graphs.* Let y* be the arc, R as above, J[y] = ∫ (y − R√(1+y'²)) dx. As √(1+p²) is strictly convex in p, for any admissible y, with η=y−y*,

J[y] − J[y*] ≤ ∫ ( η − R y*'η'/√(1+y*'²) ) dx = ∫ (η + xη') dx = [xη] = 0,

using y*'/√(1+y*'²) = −x/R and η(±a/2)=0. If L[y]=ℓ=L[y*], this says A[y] ≤ A[y*]. Equality forces η'=0 (a.e.), hence y=y*.

*Among all curves.* Let Γ be any curve of length ℓ joining the ends of the fence, and let Γ' be the fixed major arc completing y* to the full circle of radius R. The closed curve Γ∪Γ' has signed area (area between Γ and fence) + (constant) and length 2πR, the same for every Γ. By the isoperimetric inequality for closed curves its area is at most πR², attained only by the circle. So Γ=y* is the unique maximiser even if non-graphs are allowed.

## Final results
- The fencing must form an arc of a circle through the ends of the fence, bulging outward (a minor arc).
- Half-angle θ∈(0,π/2) is the unique root of sinθ/θ = a/ℓ; radius R = ℓ/(2θ) = a/(2 sinθ).
- Maximal area R²(θ − sinθcosθ) = ℓ²(θ − sinθcosθ)/(4θ²).

## Check output
```
a=1 l=1.1: theta=0.748987 R=0.734326 arc area=0.134977; best 40-segment polyline=0.134929
a=1 l=1.3: theta=1.221496 R=0.532134 arc area=0.254828; best 40-segment polyline=0.254721
a=2 l=3.0: theta=1.495782 R=1.002820 arc area=1.429075; best 40-segment polyline=1.428373
PASS
```
The polylines are optimised over free segment directions, so they are not restricted to graphs.

## Confidence
High. No problem with the statement.
