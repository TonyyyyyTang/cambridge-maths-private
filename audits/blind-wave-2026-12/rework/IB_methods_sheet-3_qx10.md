# IB_methods_sheet-3_qx10 (blind rework)

## First integral
The Euler-Lagrange equation is $\frac{d}{dx}f_{y'}=f_y$. For a $C^2$ solution, as $f$ has no explicit $x$,
$$\frac{d}{dx}\left(f-y'f_{y'}\right)=y'f_y+y''f_{y'}-y''f_{y'}-y'\frac{d}{dx}f_{y'}=y'\left(f_y-\frac{d}{dx}f_{y'}\right)=0,$$
so $f-y'f_{y'}$ is constant.

## The curve
Introduce a multiplier $-y_0$ for the length: the minimiser makes $\int f\,dx$ stationary with
$$f(y,y')=(y-y_0)(1+y'^2)^{1/2}.$$
(The multiplier rule applies because the length functional is not itself stationary at the curve: its only extremals are straight lines, and the straight line has length $2a<2L$.)

First integral: $(y-y_0)\sqrt{1+y'^2}-\dfrac{(y-y_0)y'^2}{\sqrt{1+y'^2}}=c$, i.e.
$$\frac{y-y_0}{\sqrt{1+y'^2}}=c.\tag{1}$$
The Euler-Lagrange equation itself is
$$\frac{d}{dx}\left(\frac{(y-y_0)y'}{\sqrt{1+y'^2}}\right)=\sqrt{1+y'^2},\quad\text{i.e. by (1)}\quad c\,y''=\sqrt{1+y'^2}.\tag{2}$$
So $c\neq0$ (the right side is $\ge1$), and by (1) again $y''=(y-y_0)/c^2$. Hence $y-y_0=P\cosh(x/c)+Q\sinh(x/c)$. Squaring (1), $c^2=(y-y_0)^2-c^2y'^2=P^2-Q^2$. Thus $|P|>|Q|$ and we may write this as $\pm c\cosh((x-x_0)/c)$; by (1) $y-y_0$ has the sign of $c$, so
$$y-y_0=c\cosh\left(\frac{x-x_0}{c}\right).$$
(Using (2) also rules out the spurious constant solution $y=y_0+c$ of (1), and curves glued from it.)

## Constants
$y(-a)=y(a)$ gives $\cosh\frac{a-x_0}{c}=\cosh\frac{a+x_0}{c}$, so $x_0=0$ (as $a\ne0$). Then $y(a)=b$ gives $y_0=b-c\cosh(a/c)$. The length is
$$2L=\int_{-a}^a\sqrt{1+\sinh^2(x/c)}\,dx=\int_{-a}^a\cosh(x/c)\,dx=2c\sinh(a/c),$$
so the equation for $c$ is
$$\boxed{\,c\sinh\frac ac=L\,}.$$

## Unique positive solution
Put $u=a/c>0$: the equation is $g(u):=\dfrac{\sinh u}{u}=\dfrac La$. Now $g'(u)=\dfrac{h(u)}{u^2}$, $h(u)=u\cosh u-\sinh u$, with $h(0)=0$ and $h'(u)=u\sinh u>0$ for $u>0$. So $g$ is continuous and strictly increasing on $(0,\infty)$, with $g\to1$ as $u\to0^+$ and $g\to\infty$ as $u\to\infty$. Since $L/a>1$ there is exactly one $u>0$, hence exactly one $c=a/u>0$. $\blacksquare$

## Sign of $c$
The equation is even in $c$, so $-c$ is the only other root; it gives the inverted arch. The positive root gives the minimum. Proof: use arc length $s\in[-L,L]$. Competitors satisfy $y(\pm L)=b$, $\int_{-L}^{L}\sqrt{1-y_s^2}\,ds=2a$, and have energy $\int y\,ds$. Let $\phi(q)=-c\sqrt{1-q^2}$, convex for $c>0$. For the catenary $s=c\sinh(x/c)$ and $\phi'(y_s)=c\,y_s/\sqrt{1-y_s^2}=c\,y'(x)=s$. For a competitor $y+\eta$, $\eta(\pm L)=0$, convexity and the common constraint give
$$\int(y+\eta)ds-\int y\,ds=\int[\eta+\phi(y_s+\eta_s)-\phi(y_s)]ds\ge\int(\eta+s\,\eta_s)ds=\int(\eta-\eta)\,ds=0.$$
For $c<0$ the inequality reverses (a maximum). So the hanging cable has $c>0$.

## Final results
- $f-y'f_{y'}=$ const.
- $y-y_0=c\cosh((x-x_0)/c)$ with $x_0=0$, $y_0=b-c\cosh(a/c)$.
- $c\sinh(a/c)=L$; exactly one positive root when $L>a$.

## Check output
First-integral identity verified symbolically for two sample $f$. For $a=1,b=2,L=1.5$: $c\sinh(a/c)$ strictly decreasing with a single crossing, $c=0.616473$, $y_0=0.378261$, length $3.000000$; direct constrained minimisation of an 80-link chain (no Euler-Lagrange input) agrees with the catenary to $1.0\times10^{-4}$ (energy 4.18397 against 4.18386; inverted arch 7.816). PASS.

Confidence: high.
