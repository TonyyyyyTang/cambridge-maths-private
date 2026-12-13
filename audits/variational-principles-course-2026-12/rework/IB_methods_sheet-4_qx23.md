Blind audit rework (Claude Opus 5.5 fresh auditor subagent, 2026-12-13).

# IB/methods/sheet-4/qx23 — Laplace's equation revisited

## Transcription check
Rendered `private/raw/sheets/IB/methods/2006-07/sheet-4.pdf` page 2 at 150 dpi; question 9.
**transcription: ok.** Every symbol, the two expressions for $J$, the definitions of $\psi$, $\mathbf E$, $\epsilon$ and the
final sentence agree word for word, including the printed typo "that $J$ is takes an extremal value" (faithfully kept).
The printed title is underlined italics; `\emph{...}` is an acceptable rendering.

## Setting and assumptions
* $V$ is a bounded region with piecewise smooth boundary $\partial V$, outward unit normal $\mathbf n$.
* The permittivity $\epsilon$ is a positive **constant** (homogeneous medium). (See Remark 2 for variable $\epsilon$.)
* The potential is prescribed on the boundary, $\psi=\psi_0$ on $\partial V$ (e.g. conductors held at fixed potentials).
  Admissible competitors are $C^2$ functions on $\bar V$ with these boundary values.
* Since $\mathbf E=-\nabla\psi$, the two expressions coincide; the variation must be taken with respect to $\psi$, not $\mathbf E$:
  $\mathbf E$ is not free (it must be a gradient, $\nabla\times\mathbf E=\mathbf 0$). Varying $\mathbf E$ freely would give only $\mathbf E=\mathbf 0$.

## Solution
Let $\psi$ be admissible and $\eta\in C^2(\bar V)$ with $\eta=0$ on $\partial V$, so $\psi+h\eta$ is admissible for all real $h$. Expanding,
\[
J[\psi+h\eta]=J[\psi]+h\,\epsilon\int_V\nabla\psi\cdot\nabla\eta\,dV+\frac{h^2}{2}\epsilon\int_V|\nabla\eta|^2\,dV ,
\]
exactly (the functional is quadratic). Hence the first variation is
\[
\delta J=\frac{d}{dh}J[\psi+h\eta]\Big|_{h=0}=\epsilon\int_V\nabla\psi\cdot\nabla\eta\,dV .
\]
By the product rule $\nabla\cdot(\eta\nabla\psi)=\nabla\eta\cdot\nabla\psi+\eta\nabla^2\psi$, and by the divergence theorem
\[
\int_V\nabla\psi\cdot\nabla\eta\,dV=\oint_{\partial V}\eta\,\frac{\partial\psi}{\partial n}\,dS-\int_V\eta\,\nabla^2\psi\,dV
=-\int_V\eta\,\nabla^2\psi\,dV ,
\]
since $\eta=0$ on $\partial V$. Therefore
\[
\delta J=-\epsilon\int_V\eta\,\nabla^2\psi\,dV .
\]
$J$ is extremal (stationary) at $\psi$ iff $\delta J=0$ for every admissible $\eta$, i.e. iff $\int_V\eta\,\nabla^2\psi\,dV=0$ for all such $\eta$ (we used $\epsilon\neq0$).

**Fundamental lemma.** Let $f=\nabla^2\psi$, continuous on $V$. Suppose $f(\mathbf x_0)\neq0$ at some interior point, say $f(\mathbf x_0)>0$. By continuity
$f>0$ on a ball $B=\{|\mathbf x-\mathbf x_0|<r\}$ with $\bar B\subset V$. Take $\eta(\mathbf x)=(r^2-|\mathbf x-\mathbf x_0|^2)^3$ in $B$ and $\eta=0$ outside;
this is $C^2$, vanishes on $\partial V$, and is $>0$ in $B$. Then $\int_V\eta f\,dV>0$, a contradiction. (Same with signs reversed if $f(\mathbf x_0)<0$.) Hence $f\equiv0$ in $V$.

So an extremum requires
\[
\boxed{\nabla^2\psi=0\ \text{ in } V,}
\]
Laplace's equation (with $\psi=\psi_0$ on $\partial V$). Conversely, if $\nabla^2\psi=0$ then $\delta J=0$ for all $\eta$.

**Nature of the extremum.** From the exact expansion with $\nabla^2\psi=0$,
$J[\psi+h\eta]-J[\psi]=\tfrac12h^2\epsilon\int_V|\nabla\eta|^2dV\ge0$, with equality only if $\nabla\eta\equiv0$, i.e. (as $\eta=0$ on $\partial V$) $\eta\equiv0$.
So the harmonic $\psi$ is the strict global minimum of the energy, and it is unique.

**Remark 1 (free boundary).** If $\psi$ is not prescribed on part $S$ of $\partial V$, then $\eta$ need not vanish on $S$; after obtaining $\nabla^2\psi=0$
the surviving term $\epsilon\int_S\eta\,\partial\psi/\partial n\,dS=0$ for all $\eta$ gives the natural condition $\partial\psi/\partial n=0$ on $S$.

**Remark 2 (variable permittivity).** If $\epsilon=\epsilon(\mathbf x)>0$, the same computation with $\nabla\cdot(\epsilon\eta\nabla\psi)$ gives $\nabla\cdot(\epsilon\nabla\psi)=0$, which
reduces to Laplace's equation exactly when $\epsilon$ is constant. The constancy of $\epsilon$ is therefore a needed hypothesis.

## Final answer
Stationarity of $J$ under variations $\eta$ vanishing on $\partial V$ gives $\delta J=-\epsilon\int_V\eta\nabla^2\psi\,dV=0$ for all $\eta$, hence $\nabla^2\psi=0$ in $V$ (for constant $\epsilon$); the extremum is a minimum.

## Check output (`IB_methods_sheet-4_qx23_check.py`)
```
EL (const eps): True -> -eps*Laplacian(psi) = 0
EL (variable eps) = -div(eps grad psi): True
Laplacian(harm) = 0
dJ/dh at h=0 for harmonic: 0 = 0
dJ/dh at h=0 for non-harmonic: -16/pi**3 = -0.516024550931192
second variation (eps=1): -1/16 + pi**2/8 = 1.17120055013617 > 0
predicted -int eta*Lap(p) for non-harmonic: -16/pi**3 = -0.516024550931192
```
The SymPy Euler–Lagrange computation reproduces $-\epsilon\nabla^2\psi=0$ (and $-\nabla\cdot(\epsilon\nabla\psi)=0$ for variable $\epsilon$); the explicit
first variation on the unit cube vanishes for a harmonic function and equals $-\int\eta\nabla^2p$ for a non-harmonic one; the second variation is positive.

## Confidence
High. The only interpretive points are the hypotheses (constant $\epsilon$, Dirichlet data on $\partial V$), stated explicitly above.
