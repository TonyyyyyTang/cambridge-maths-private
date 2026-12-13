Blind audit rework (Claude Opus 5.5 fresh auditor subagent, 2026-12-13).

# IB/methods/sheet-4/qx20 — Fermat's principle

## Transcription check
Source: private/raw/sheets/IB/methods/2006-07/sheet-4.pdf, page 1, question 6 (rendered at 150 dpi and read).
Packet text compared word for word with the printed page: title "Fermat's principle", region $0<y<h$,
$c(y)=c_0/(1-ky)^{1/2}$ with $(0<k<1/h)$, "Show that the paths of light rays in the medium are parabolic",
entry $(-x_0,0)$, exit $(x_0,0)$, $(kx_0)^2=4ky_0(1-ky_0)$, "$y_0$ $(<h)$ is the greatest value of $y$ attained
on the ray path". **transcription: ok** (no discrepancies).

## Solution

**Fermat's principle.** A light ray between two points makes the travel time stationary:
$$T=\int\frac{ds}{c(y)}=\frac1{c_0}\int n(y)\,ds,\qquad n(y)=(1-ky)^{1/2}.$$
In $0<y<h$ we have $0<ky<kh<1$, so $n(y)\in(\sqrt{1-kh},1)$ is smooth and strictly positive.

**Step 1: vertical rays vs graphs.** Parametrise the ray as $(x(t),y(t))$. Then
$T=c_0^{-1}\int n(y)\sqrt{\dot x^2+\dot y^2}\,dt$ and $x$ is an ignorable coordinate, so the Euler–Lagrange
equation for $x$ integrates to
$$\frac{n(y)\dot x}{\sqrt{\dot x^2+\dot y^2}}=n(y)\cos\psi=A\quad(\text{constant}),$$
where $\psi$ is the angle of the ray to the $x$-axis (Snell's law: $\cos\psi/c$ constant).
If $A=0$ then $\dot x\equiv0$: the ray is a vertical line $x=$const (a degenerate case; it trivially satisfies
the $y$-equation since then $n(y)\,ds$ is just integrated along a fixed line). If $A\neq0$ then $\dot x$ never
vanishes, so $x$ is strictly monotone along the ray and the ray is the graph of a function $y(x)$. A ray that
enters at $(-x_0,0)$ and leaves at $(x_0,0)$ with $x_0\neq0$ is not vertical, so this is the relevant case.
Choosing orientation so that $\dot x>0$, $A>0$.

**Step 2: Euler–Lagrange equation for a graph.** With $y=y(x)$,
$$T=\frac1{c_0}\int F(y,y')\,dx,\qquad F=(1-ky)^{1/2}(1+y'^2)^{1/2}.$$
$F_y=-\tfrac{k}{2}(1-ky)^{-1/2}(1+y'^2)^{1/2}$, $F_{y'}=(1-ky)^{1/2}y'(1+y'^2)^{-1/2}$, and
$$\frac{d}{dx}F_{y'}=-\frac{k}{2}\frac{y'^2}{(1-ky)^{1/2}(1+y'^2)^{1/2}}+\frac{(1-ky)^{1/2}y''}{(1+y'^2)^{3/2}}.$$
Setting $\frac{d}{dx}F_{y'}=F_y$ and multiplying by $(1-ky)^{1/2}(1+y'^2)^{3/2}$:
$$(1-ky)y''=-\tfrac{k}{2}\big[(1+y'^2)^2-y'^2(1+y'^2)\big]=-\tfrac k2(1+y'^2),$$
$$\boxed{\,y''=-\frac{k(1+y'^2)}{2(1-ky)}\,}.\tag{1}$$

**Step 3: first integral.** $F$ has no explicit $x$, so $F-y'F_{y'}$ is constant on solutions (directly:
$\frac{d}{dx}(F-y'F_{y'})=y'(F_y-\frac d{dx}F_{y'})=0$). Here
$F-y'F_{y'}=(1-ky)^{1/2}(1+y'^2)^{-1/2}=n\cos\psi$, so
$$\frac{1-ky}{1+y'^2}=A^2,\qquad A>0. \tag{2}$$
(Direct check: $\frac{d}{dx}\frac{1-ky}{1+y'^2}=\frac{-ky'(1+y'^2)-2(1-ky)y'y''}{(1+y'^2)^2}=0$ by (1).)

**Step 4: the path is a parabola.** Substituting $1-ky=A^2(1+y'^2)$ from (2) into (1):
$$y''=-\frac{k}{2A^2}\quad\text{(constant, valid everywhere, including where }y'=0).$$
Integrating twice, $y=C+Bx-\dfrac{k}{4A^2}x^2$: every (non-vertical) ray is an arc of a parabola with vertical
axis, opening downwards (as expected: $c$ increases with $y$, and a ray curves towards the slower region,
here smaller $y$). Consistency with (2) at $x=0$ fixes $C=(1-A^2(1+B^2))/k$, and conversely every
such parabola satisfies (1) (checked symbolically). Hence light rays are parabolic.

**Step 5: the ray through $(\mp x_0,0)$.** Take $x_0>0$. From $y(x_0)=y(-x_0)=0$, $2Bx_0=0$, so $B=0$ and
$y=C-\frac{k}{4A^2}x^2$. Its greatest value is at $x=0$: $y_0=C$, where $y'=0$, so (2) gives $A^2=1-ky_0$
(positive since $y_0<h<1/k$). Thus
$$y=y_0-\frac{k\,x^2}{4(1-ky_0)}.$$
The ray lies in the medium for $|x|<x_0$ because $0<y\le y_0<h$ there. Imposing $y(x_0)=0$:
$$x_0^2=\frac{4y_0(1-ky_0)}{k}\quad\Longleftrightarrow\quad\boxed{(kx_0)^2=4ky_0(1-ky_0)}.$$

**Remark.** Regarded as an equation for $Z=ky_0$, $Z^2-Z+\frac14(kx_0)^2=0$ has real roots iff $kx_0\le1$, and
then two roots $Z_\pm=\frac12(1\pm\sqrt{1-(kx_0)^2})$ with $Z_++Z_-=1$; both give rays joining the two points
when $h$ is large enough ($y_0<h$), otherwise only the lower one. (Not asked; the numerical check finds both.)

## Final answers
- Rays satisfy $y''=-k(1+y'^2)/(2(1-ky))$ with first integral $(1-ky)/(1+y'^2)=A^2$, hence $y''=-k/(2A^2)$:
  parabolas $y=C+Bx-kx^2/(4A^2)$ (vertical lines are the degenerate $A=0$ case).
- Symmetric ray: $y=y_0-kx^2/(4(1-ky_0))$, giving $(kx_0)^2=4ky_0(1-ky_0)$.

## Check output (rework/IB_methods_sheet-4_qx20_check.py)
```
1. E-L gives y'' = -k(1+y'^2)/(2(1-ky)): True
2. F - y'F_y' = sqrt(-Y*k + 1)/sqrt(p**2 + 1)
   d/dx[(1-ky)/(1+y'^2)] on E-L solutions: 0
3. parabola y = C + Bx - k x^2/(4A^2):
   C = (-A**2*B**2 - A**2 + 1)/k ; E-L residual on parabola: 0
4. E-L residual on y = y0 - k x^2/(4(1-ky0)): 0
   x0 with y(x0)=0: [2*sqrt(y0*(-y0 + 1/k)), -2*sqrt(-y0*(y0 - 1/k))] -> (k x0)^2 - 4ky0(1-ky0) = [0, 0]
5. shooting k=0.7, x0=0.6: numerical y0 = 0.0660542112; roots of ky0(1-ky0)=(kx0)^2/4 give y0 = ['0.0660542112', '1.3625172174'] (both < 1/k = 1.428571)
   max |numerical ray - parabola| = 9.74e-14
   second (high) ray: numerical y0 = 1.3625172174
6. min over perturbations of T(perturbed) - T(parabola) = 7.435e-04 (>0 means parabola is shorter)
```

## Confidence
High. Both required results derived and checked symbolically and by independent numerical shooting of the
full Euler–Lagrange equation.
