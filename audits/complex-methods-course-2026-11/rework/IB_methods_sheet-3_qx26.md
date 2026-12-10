# IB/methods/sheet-3/qx26

## Metadata
- `transcription`: ok
- `blindness`: clean
- `archive`: `private/raw/sheets/IB/methods/2015-16/all-sheets.pdf`
- `pages`: `[6]`
- `original_question`: `12`
- `confidence`: high

## Transcription Check
Compared verbatim against the rendered 200-DPI PNG of page 6 (`IB_methods_sheet-3_qx26_p6.png`, Question 12 at the bottom of the page).
- Every word, mathematical symbol, sign, domain condition, and punctuation mark matches the printed sheet (including the exact piecewise definition of $\tilde{f}_\alpha(k)$, the factor $\frac{2i}{\pi(\alpha^2+x^2)}$, both trigonometric/hyperbolic terms, the strip $0 \le y \le 1$, and the boundary conditions $\psi(x,0)=f_1(x)$ and $\psi(x,1)=0$).
- Minor typographical differences only: the printed heading *Laplace's equation.* is underlined italic (represented as `\emph{Laplace’s equation.}`), and `\tilde{f}` vs `\widetilde f` is equivalent.
- The question ends cleanly at the bottom of page 6.

## Full Independent Solution

### Fourier transform convention
We use the Cambridge Part IB Methods Fourier transform convention:
\[
\widetilde{f}(k) = \int_{-\infty}^{\infty} f(x) e^{-ikx}\,dx, \qquad
f(x) = \frac{1}{2\pi} \int_{-\infty}^{\infty} \widetilde{f}(k) e^{ikx}\,dk.
\]

---

### Part 1: Inverse Fourier transform of $\widetilde{f}_\alpha(k)$

Since $\widetilde{f}_\alpha(k)$ vanishes for $|k| > 1$ and is smooth on $[-1, 1]$, its inverse Fourier transform is given by the convergent integral
\[
f_\alpha(x) = \frac{1}{2\pi} \int_{-1}^{1} \bigl(e^{k\alpha} - e^{-k\alpha}\bigr) e^{ikx}\,dk
= \frac{1}{2\pi} \int_{-1}^{1} \Bigl(e^{k(\alpha + ix)} - e^{k(-\alpha + ix)}\Bigr)\,dk.
\]

**Case 1: $\alpha \neq 0$.**  
Since $\alpha \in \mathbb{R} \setminus \{0\}$ and $x \in \mathbb{R}$, both $\alpha + ix$ and $-\alpha + ix$ are nonzero. Evaluating each exponential integral directly:
\[
\int_{-1}^{1} e^{k(\alpha + ix)}\,dk
= \left[\frac{e^{k(\alpha + ix)}}{\alpha + ix}\right]_{-1}^{1}
= \frac{e^{\alpha + ix} - e^{-(\alpha + ix)}}{\alpha + ix}
= \frac{2\sinh(\alpha + ix)}{\alpha + ix}.
\]
Replacing $\alpha$ by $-\alpha$ (and noting $\sinh(-w) = -\sinh w$):
\[
\int_{-1}^{1} e^{k(-\alpha + ix)}\,dk
= \frac{2\sinh(-\alpha + ix)}{-\alpha + ix}
= \frac{-2\sinh(\alpha - ix)}{-(\alpha - ix)}
= \frac{2\sinh(\alpha - ix)}{\alpha - ix}.
\]
Substituting both integrals into $f_\alpha(x)$:
\[
f_\alpha(x) = \frac{1}{\pi}\left[\frac{\sinh(\alpha + ix)}{\alpha + ix} - \frac{\sinh(\alpha - ix)}{\alpha - ix}\right]
= \frac{(\alpha - ix)\sinh(\alpha + ix) - (\alpha + ix)\sinh(\alpha - ix)}{\pi(\alpha^2 + x^2)}.
\]
Using the addition formula $\sinh(\alpha \pm ix) = \sinh\alpha\cos x \pm i\cosh\alpha\sin x$:
\begin{align*}
(\alpha - ix)\sinh(\alpha + ix)
&= (\alpha\sinh\alpha\cos x + x\cosh\alpha\sin x)
   + i(\alpha\cosh\alpha\sin x - x\sinh\alpha\cos x), \\
(\alpha + ix)\sinh(\alpha - ix)
&= (\alpha\sinh\alpha\cos x + x\cosh\alpha\sin x)
   - i(\alpha\cosh\alpha\sin x - x\sinh\alpha\cos x).
\end{align*}
Subtracting the second identity from the first cancels the real parts and doubles the imaginary part:
\[
f_\alpha(x) = \frac{2i}{\pi(\alpha^2 + x^2)}\bigl(\alpha\cosh\alpha\sin x - x\cos x\sinh\alpha\bigr).
\]

**Case 2: $\alpha = 0$.**  
When $\alpha = 0$, $\widetilde{f}_0(k) = e^0 - e^0 = 0$ for all $k$, so $f_0(x) = 0$ for all $x \in \mathbb{R}$. The closed-form expression gives $0$ for all $x \neq 0$, and has a removable singularity of value $0$ at $(\alpha, x) = (0, 0)$ since
\[
\alpha\cosh\alpha\sin x - x\cos x\sinh\alpha
= \frac{1}{3}\alpha x(\alpha^2 + x^2) + O\bigl((\alpha^2 + x^2)^3\bigr)
\]
as $(\alpha, x) \to (0, 0)$.

This establishes the required formula for all real $\alpha$.

---

### Part 2: Solution of Laplace's equation in the infinite strip $0 \le y \le 1$

We seek $\psi(x, y)$ solving
\[
\frac{\partial^2 \psi}{\partial x^2} + \frac{\partial^2 \psi}{\partial y^2} = 0, \qquad -\infty < x < \infty,\quad 0 < y < 1,
\]
with boundary conditions $\psi(x, 0) = f_1(x)$ and $\psi(x, 1) = 0$ for all $x \in \mathbb{R}$. For the Fourier transform in $x$ to be well-defined and to single out the unique bounded solution in the strip, we impose the decay condition $\psi(x, y),\, \frac{\partial\psi}{\partial x}(x, y) \to 0$ as $|x| \to \infty$ (consistent with $f_1(x) = O(|x|^{-1})$ as $|x| \to \infty$).

Take the Fourier transform with respect to $x$:
\[
\widetilde{\psi}(k, y) = \int_{-\infty}^{\infty} \psi(x, y) e^{-ikx}\,dx.
\]
Integrating by parts twice and using the decay as $|x| \to \infty$, we obtain
\[
\int_{-\infty}^{\infty} \frac{\partial^2 \psi}{\partial x^2}(x, y) e^{-ikx}\,dx
= (ik)^2 \widetilde{\psi}(k, y) = -k^2 \widetilde{\psi}(k, y).
\]
Hence Laplace's equation transforms into the ordinary differential equation in $y$ (for each fixed $k \in \mathbb{R}$):
\[
\frac{\partial^2 \widetilde{\psi}}{\partial y^2}(k, y) - k^2 \widetilde{\psi}(k, y) = 0, \qquad 0 < y < 1,
\]
subject to the transformed boundary conditions
\[
\widetilde{\psi}(k, 0) = \widetilde{f}_1(k) = \begin{cases} e^k - e^{-k}, & |k| \le 1, \\ 0, & |k| > 1, \end{cases}
\qquad \widetilde{\psi}(k, 1) = 0.
\]
(Note: since $\widetilde{f}_1 \in L^1(\mathbb{R}) \cap L^2(\mathbb{R})$ is piecewise smooth with jump discontinuities only at $k = \pm 1$, Fourier inversion identifies $\widetilde{\psi}(k, 0) = \widetilde{f}_1(k)$ for all $k \neq \pm 1$; modifying isolated points does not affect the inverse transform integral.)

Solving the ODE in $y$:
- **For $k \neq 0$:** The general solution is
  \[
  \widetilde{\psi}(k, y) = C(k)\sinh\bigl(k(1 - y)\bigr) + D(k)\sinh(ky).
  \]
  The condition $\widetilde{\psi}(k, 1) = 0$ gives $D(k)\sinh k = 0$; since $k \neq 0$ is real, $\sinh k \neq 0$, so $D(k) = 0$.
  The condition $\widetilde{\psi}(k, 0) = \widetilde{f}_1(k)$ then gives $C(k)\sinh k = \widetilde{f}_1(k)$.
  For $0 < |k| \le 1$, $\widetilde{f}_1(k) = e^k - e^{-k} = 2\sinh k$, hence $C(k) = 2$.
  For $|k| > 1$, $\widetilde{f}_1(k) = 0$, hence $C(k) = 0$.
- **For $k = 0$:** The ODE is $\frac{\partial^2 \widetilde{\psi}}{\partial y^2}(0, y) = 0$, so $\widetilde{\psi}(0, y) = A_0 + B_0 y$. Since $\widetilde{\psi}(0, 0) = \widetilde{f}_1(0) = 0$ and $\widetilde{\psi}(0, 1) = 0$, we obtain $A_0 = B_0 = 0$, so $\widetilde{\psi}(0, y) = 0$.

Combining all $k \in \mathbb{R}$, for every $y \in [0, 1]$ we have
\[
\widetilde{\psi}(k, y) = \begin{cases} 2\sinh\bigl(k(1-y)\bigr) = e^{k(1-y)} - e^{-k(1-y)}, & |k| \le 1, \\ 0, & |k| > 1, \end{cases}
= \widetilde{f}_{1-y}(k).
\]

Applying Part 1 with $\alpha = 1 - y$, the inverse Fourier transform gives
\[
\psi(x, y) = f_{1-y}(x)
= \frac{2i}{\pi\bigl((1-y)^2 + x^2\bigr)}\Bigl((1-y)\cosh(1-y)\sin x - x\cos x\sinh(1-y)\Bigr)
\]
(with continuous value $\psi(0, 1) = 0$ at the removable $0/0$ point $(x, y) = (0, 1)$).

### Direct Verification of Smoothness, PDE, and Boundary Conditions
From the compactly supported integral representation
\[
\psi(x, y) = \frac{1}{2\pi} \int_{-1}^{1} \bigl(e^{k(1-y)} - e^{-k(1-y)}\bigr) e^{ikx}\,dk,
\]
differentiation under the integral sign is justified to all orders on $\mathbb{R}^2$, giving directly
\[
\left(\frac{\partial^2}{\partial x^2} + \frac{\partial^2}{\partial y^2}\right)\psi(x, y)
= \frac{1}{2\pi}\int_{-1}^{1} (-k^2 + k^2)\bigl(e^{k(1-y)} - e^{-k(1-y)}\bigr)e^{ikx}\,dk = 0.
\]
Equivalently, with $z = x + iy$, $\psi(x, y) = \frac{2i}{\pi}\operatorname{Im}\!\left(\frac{\sinh(1 + iz)}{1 + iz}\right)$, which is manifestly harmonic on all of $\mathbb{R}^2$ (as $\frac{\sinh w}{w}$ is entire), satisfies $\psi(x, 0) = f_1(x)$, $\psi(x, 1) = 0$ for all $x \in \mathbb{R}$, and decays as $O(|x|^{-1})$ uniformly in $y \in [0, 1]$ as $|x| \to \infty$.

## Final Answers
1. The inverse Fourier transform of $\widetilde{f}_\alpha(k)$ is proved to be
   \[
   f_\alpha(x) = \frac{2i}{\pi(\alpha^2 + x^2)}\bigl(\alpha\cosh\alpha\sin x - x\cos x\sinh\alpha\bigr)
   \]
   (with $f_0(x) \equiv 0$, continuously extending the removable singularity at $\alpha = x = 0$).
2. The transformed solution is $\widetilde{\psi}(k, y) = \widetilde{f}_{1-y}(k)$, yielding the solution to Laplace's equation in $0 \le y \le 1$ (vanishing as $|x| \to \infty$):
   \[
   \psi(x, y) = f_{1-y}(x)
   = \frac{2i}{\pi\bigl((1-y)^2 + x^2\bigr)}\Bigl((1-y)\cosh(1-y)\sin x - x\cos x\sinh(1-y)\Bigr),
   \]
   with $\psi(0, 1) = 0$ by continuity.

## Verification Script & Output
Command:
```bash
python3 "/Users/tony/Cambridge All-in-one Maths/private/audits/complex-methods-course-2026-11/rework/IB_methods_sheet-3_qx26_check.py"
```
Output (exit code `0`):
```text
IB/methods/sheet-3/qx26 verification PASSED
  max inverse FT quadrature error   = 5.071e-13
  max discrete |nabla^2 psi|        = 1.931e-10
  max holomorphic identity error    = 5.551e-17
  max boundary condition error      = 0.000e+00
```
