Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

transcription: ok (compared word for word with sheet-1.pdf page 1, question 2, rendered at 150 dpi). Page 1 prints no conventions at its head. Page 2 prints "Every answer should include a relevant sketch" just before question 8.

## Solution

**(i)** On a streamline dx/ds = αx, dy/ds = −αy, so d(xy)/ds = αxy − αxy = 0 and xy = c. (Equivalently ψ = αxy, since ψ_y = αx = u and −ψ_x = −αy = v.)
Conversely, solving, x = x₁e^{αs}, y = y₁e^{−αs}. Hence:
- c ≠ 0: each of the two branches of the hyperbola xy = c is a complete streamline (x and y keep their signs).
- c = 0: the four half-axes, and the stagnation point at the origin. This case is lost if one divides by x or y.

The sketch must show: rectangular hyperbolae in all four quadrants with the axes as asymptotes; both axes as streamlines; stagnation point at O; arrows out along the x-axis (u has the sign of x) and in along the y-axis (v has the opposite sign to y).

**(ii)** A particle starting at (X, Y) satisfies ẋ = αx, ẏ = −αy, so x = Xe^{αt}, y = Ye^{−αt}. This map is a bijection of the plane with inverse X = xe^{−αt}, Y = ye^{αt}. So (x, y) is on the marked curve at time t if and only if X² + Y² = a², i.e.

x²e^{−2αt} + y²e^{2αt} = a².

It is an ellipse centred at O with semi-axes ae^{αt} along x and ae^{−αt} along y.

**(iii)** No. The ellipse has area π(ae^{αt})(ae^{−αt}) = πa². The reason is incompressibility: for the region S(t) inside a material curve C(t), whose boundary moves with normal velocity u·n,
dA/dt = ∮_C u·n dl = ∫_S ∇·u dS = 0, because ∇·u = α − α = 0.
(Equivalently the Jacobian of (X, Y) → (x, y) is e^{αt}e^{−αt} = 1.)

## Final answers
- (i) xy = const, including the axes.
- (ii) x²e^{−2αt} + y²e^{2αt} = a².
- (iii) No; the area stays πa², because ∇·u = 0.

## Check output
```
streamlines: u.grad(xy) = 0, psi = alpha x y: ok
material curve: DF/Dt = 0 and F = X^2 + Y^2: ok
area = pi*a**2 ; div u = 0: ok
numerical advection: curve residual 8.9e-12, area change 2.7e-11: ok
```

Confidence: very high.
