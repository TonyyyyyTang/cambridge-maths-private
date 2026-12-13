Blind audit rework (Claude Opus 5.5 fresh auditor subagent, 2026-12-13).

# IB/methods/sheet-4/qx21 — The catenary

## Transcription check
Source: private/raw/sheets/IB/methods/2006-07/sheet-4.pdf, pages 1–2, question 7 (both pages rendered at
150 dpi and read). Compared word for word: title "The catenary", $\delta\int_{x_1}^{x_2}f(y,y')dx=0$ with
$y(x_1),y(x_2)$ fixed, first integral $f-y'\partial f/\partial y'=$ constant; end points $(-a,b)$, $(a,b)$;
potential energy $\int_{-a}^a y(1+y'^2)^{1/2}dx$; constraint $\int_{-a}^a(1+y'^2)^{1/2}dx=2L$, $L>a$;
catenary $y-y_0=c\cosh((x-x_0)/c)$; "Find an equation for $c$, and show that it has a unique positive
solution." Only typographic differences (the PDF prints $y^{'}$ with a raised prime; display layout).
**transcription: ok.**

## Solution

### Part 1: the Euler–Lagrange equation and its first integral
Let $J[y]=\int_{x_1}^{x_2}f(y,y')\,dx$ with $f$ of class $C^2$, and consider $C^2$ functions $y$ with
fixed end values. For a $C^2$ perturbation $\eta$ with $\eta(x_1)=\eta(x_2)=0$,
$$\frac{d}{d\varepsilon}J[y+\varepsilon\eta]\Big|_{\varepsilon=0}=\int_{x_1}^{x_2}\big(f_y\eta+f_{y'}\eta'\big)dx
=\big[f_{y'}\eta\big]_{x_1}^{x_2}+\int_{x_1}^{x_2}\Big(f_y-\frac{d}{dx}f_{y'}\Big)\eta\,dx .$$
The boundary term vanishes. $\delta J=0$ for all such $\eta$ forces $E(x):=f_y-\frac{d}{dx}f_{y'}\equiv0$: $E$ is
continuous, and if $E(\xi)\neq0$, say $E>0$ on $(\xi-\delta,\xi+\delta)\subset(x_1,x_2)$, take
$\eta=(x-\xi+\delta)^3(\xi+\delta-x)^3$ there and $0$ elsewhere ($C^2$, vanishing at the ends); then
$\int E\eta>0$, a contradiction. So the Euler–Lagrange equation is
$$\frac{d}{dx}\frac{\partial f}{\partial y'}-\frac{\partial f}{\partial y}=0 .$$
Since $f$ has no explicit $x$-dependence, along any $C^2$ solution
$$\frac{d}{dx}\Big(f-y'f_{y'}\Big)=f_yy'+f_{y'}y''-y''f_{y'}-y'\frac{d}{dx}f_{y'}
=y'\Big(f_y-\frac{d}{dx}f_{y'}\Big)=0,$$
so $f(y,y')-y'\,\partial f/\partial y'=$ constant (the first integral).

### Part 2: the constrained problem — Lagrange multiplier
Minimise $E[y]=\int_{-a}^a y\sqrt{1+y'^2}\,dx$ subject to $G[y]=\int_{-a}^a\sqrt{1+y'^2}\,dx=2L$, $y(\pm a)=b$.

*Justification of the multiplier.* If $y$ is a constrained extremum and $y$ is **not** stationary for $G$, there is
$\eta_2$ (vanishing at $\pm a$) with $\delta G[\eta_2]\neq0$. For any admissible $\eta_1$ consider
$\Phi(\varepsilon_1,\varepsilon_2)=E[y+\varepsilon_1\eta_1+\varepsilon_2\eta_2]$ and
$\Gamma(\varepsilon_1,\varepsilon_2)=G[\dots]-2L$. Since $\partial_{\varepsilon_2}\Gamma(0,0)\ne0$, the
finite-dimensional Lagrange multiplier theorem gives $\lambda$ with $\nabla\Phi=\lambda\nabla\Gamma$ at $0$, and
$\lambda=\delta E[\eta_2]/\delta G[\eta_2]$ is independent of $\eta_1$. Hence $\delta E[\eta_1]=\lambda\,\delta G[\eta_1]$
for all $\eta_1$, i.e. $y$ is stationary for $\int (y-\lambda)\sqrt{1+y'^2}\,dx$ (unconstrained, fixed ends).
The non-degeneracy holds: stationary curves of $G$ satisfy (first integral) $1/\sqrt{1+y'^2}=$ const, so $y'$ is
constant and $y\equiv b$, of length $2a\neq2L$ (as $L>a$). So it is not admissible.

### Part 3: solving the Euler–Lagrange equation
Put $Y=y-\lambda$ and $f=Y\sqrt{1+Y'^2}$ ($Y'=y'$). The first integral gives
$$Y\sqrt{1+Y'^2}-\frac{Y'^2Y}{\sqrt{1+Y'^2}}=\frac{Y}{\sqrt{1+Y'^2}}=c\quad\text{(constant)}.\tag{1}$$
If $c=0$ then $Y\equiv0$, i.e. $y\equiv\lambda$, a horizontal segment of length $2a\neq2L$: excluded. So $c\neq0$, and
by (1) $Y$ never vanishes and has the sign of $c$.
The full E–L equation: $\frac{d}{dx}\frac{YY'}{w}=w$ with $w=\sqrt{1+Y'^2}$, i.e.
$\frac{Y'^2}{w}+\frac{YY''}{w^3}=w$, so $YY''=w^2(w^2-Y'^2)=1+Y'^2$. Using $Y=cw$ from (1),
$$Y''=\frac{w^2}{cw}=\frac{w}{c}=\frac{Y}{c^2}\qquad\text{(everywhere, no division by }Y').$$
Hence $Y=\alpha e^{x/c}+\beta e^{-x/c}$. Substituting in (1) squared, $Y^2-c^2Y'^2=c^2$ gives $4\alpha\beta=c^2>0$,
so $\alpha,\beta$ have the same sign, which is the sign of $Y$, i.e. of $c$. Define $x_0$ by
$e^{2x_0/c}=\beta/\alpha$. Then $\alpha=\frac{c}{2}e^{-x_0/c}$, $\beta=\frac c2e^{x_0/c}$ (signs and product check:
$\alpha\beta=c^2/4$, $\alpha/\beta=e^{-2x_0/c}$), so
$$Y=c\cosh\frac{x-x_0}{c},\qquad\text{i.e.}\qquad \boxed{\,y-y_0=c\cosh\Big(\frac{x-x_0}{c}\Big),\ y_0=\lambda.}$$
So the curve is a catenary.

### Part 4: the equation for $c$
*End conditions.* $y(a)=y(-a)$ gives $\cosh\frac{a-x_0}{c}=\cosh\frac{a+x_0}{c}$; $\cosh$ is even and injective on
$[0,\infty)$, so $|a-x_0|=|a+x_0|$, hence $ax_0=0$ and $x_0=0$. Then $y_0=b-c\cosh(a/c)$.

*Length.* $y'=\sinh(x/c)$, $\sqrt{1+y'^2}=\cosh(x/c)>0$, so
$$2L=\int_{-a}^a\cosh\frac xc\,dx=2c\sinh\frac ac\qquad\Longrightarrow\qquad\boxed{\,c\sinh\frac{a}{c}=L\,}
\quad\Big(\text{equivalently }\frac{\sinh t}{t}=\frac La,\ t=\frac ac\Big).$$

*Unique positive solution.* Let $g(t)=\sinh t/t$ for $t>0$. Then $g'(t)=h(t)/t^2$ with
$h(t)=t\cosh t-\sinh t$; $h(0)=0$ and $h'(t)=t\sinh t>0$ for $t>0$, so $h>0$ and $g$ is strictly increasing on
$(0,\infty)$. Also $g(t)\to1$ as $t\to0^+$ and $g(t)\ge e^t/(4t)\to\infty$ (for $t\ge \ln 2$, $\sinh t\ge e^t/4$). By continuity and
strict monotonicity, $g(t)=L/a$ has exactly one root $t^*>0$ precisely because $L/a>1$ (and none if $L\le a$).
Then $c=a/t^*$ is the unique positive solution of $c\sinh(a/c)=L$.

*Sign of $c$ for the minimiser.* $c\sinh(a/c)$ is even in $c$, so $-c$ also solves it; it gives
$y=b+|c|(\cosh(a/c)-\cosh(x/c))$, the reflection of the $c>0$ curve in $y=b$ (an inverted arch). Under
reflection $y\mapsto2b-y$, $E\mapsto 2b\cdot2L-E$. The $c>0$ curve has $y<b$ on $(-a,a)$, so its energy is $<2bL$ and
the arch's is $>2bL$. Hence the hanging cable (minimum) is the $c>0$ catenary, consistent with the question.

## Final answers
- First integral: $f-y'f_{y'}=$ const, from $\frac{d}{dx}(f-y'f_{y'})=y'(f_y-\frac{d}{dx}f_{y'})$.
- Cable: $(y-\lambda)/\sqrt{1+y'^2}=c$ gives $y-y_0=c\cosh((x-x_0)/c)$, with $y_0=\lambda$ (the multiplier); here
  $x_0=0$ and $y_0=b-c\cosh(a/c)$.
- Equation for $c$: $c\sinh(a/c)=L$ (i.e. $\sinh t/t=L/a$, $t=a/c$), with a unique positive root because
  $\sinh t/t$ increases strictly from $1$ to $\infty$ on $(0,\infty)$ and $L/a>1$.

## Check output (rework/IB_methods_sheet-4_qx21_check.py)
```
1. d/dx(f - y'f_y') - y'(f_y - d/dx f_y') = 0
2. E-L residual on catenary, c=3/2: 0
2. E-L residual on catenary, c=-3/2: 0
   (y-lambda)/sqrt(1+y'^2) at c=3/2, x=0.37, x0=0.1: 1.50000000000000
   (y-lambda)/sqrt(1+y'^2) at c=-3/2, x=0.37, x0=0.1: -1.50000000000000
   Y^2 - c^2 Y'^2 for Y = alpha e^{x/c} + beta e^{-x/c}: 4*alpha*beta
3. 1 + sinh^2 - cosh^2 = 0 (cosh>0, so sqrt(1+y'^2) = cosh(x/c))
   length = 2*cp*sinh(ap/cp)  (equation: c sinh(a/c) = L)
   numeric check a=3, c=2: integral = 8.51711782037927  2c sinh(a/c) = 8.51711782037927
4. g' * t^2 = 0 + h,  h' = t*sinh(t)  h(0) = 0
   lim_{t->0+} g = 1 , lim_{t->oo} g = oo
   numerically monotone on (0,30]: True
5. a=1.0, L=1.5: c = 0.6164729395, y0 = -1.6217394628, check c sinh(a/c) = 1.500000000000
   (-c) sinh(a/(-c)) = 1.500000000000  (negative root = inverted arch)
   SLSQP success=True; max |discrete minimiser - catenary| = 9.85e-06
   energy hanging (c>0) = -1.816097, arch (c<0) = 1.816097
```
(The direct discretised constrained minimisation with $N=200$ segments reproduces the catenary to $10^{-5}$.)

## Confidence
High.
