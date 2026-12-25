# IB/electromagnetism/sheet-2/qx18: blind solution

**Statement.** "carrying a current density $I$ of uniform density $J$" is printed like this on the original page (checked). It must mean a *current* $I$ of uniform density $J$, since $I=\pi a^2J$. So $\mathbf J=J\mathbf e_z$ for $s<a$ and $\mathbf 0$ for $s>a$. The conductor is taken as infinitely long, the current steady, and no external field is applied.

## Magnetic field
By Biot-Savart, $\mathbf B$ is a sum of terms along $\mathbf J\times(\mathbf r-\mathbf r')$, so $\mathbf B\perp\mathbf e_z$ and $B_z=0$. The system is invariant under translation along $z$ and rotation about the axis, so the components depend on $s$ only: $\mathbf B=B_s(s)\mathbf e_s+B(s)\mathbf e_\phi$. The flux of $\mathbf B$ out of a coaxial cylinder of radius $s$, length $\ell$ is $2\pi s\ell B_s=0$ ($\nabla\cdot\mathbf B=0$; the ends contribute nothing as $B_z=0$), so $B_s=0$. Hence $\mathbf B=B(s)\mathbf e_\phi$.

Apply Ampère's law $\oint_C\mathbf B\cdot d\mathbf r=\mu_0\int_S\mathbf J\cdot d\mathbf S$ to the circle of radius $s<a$ about the axis, taken anticlockwise about $\mathbf e_z$:
$$2\pi sB(s)=\mu_0\pi s^2J\quad\Longrightarrow\quad B=\tfrac12\mu_0Js .$$
(Outside, $2\pi sB=\mu_0I$, so $B=\mu_0Ja^2/2s$, continuous at $s=a$.)

## Force per unit volume
$$\mathbf F=\mathbf J\times\mathbf B=J\cdot\tfrac12\mu_0Js\;\mathbf e_z\times\mathbf e_\phi=-\tfrac12\mu_0J^2s\,\mathbf e_s ,$$
using $\mathbf e_z\times\mathbf e_\phi=-\mathbf e_s$. The force is radially inward (the pinch effect). It is the same for either sign of $J$.

## Pressure
$\nabla p=\mathbf F$ has only an $\mathbf e_s$ component, so $\partial p/\partial\phi=\partial p/\partial z=0$, $p=p(s)$ and
$$\frac{dp}{ds}=-\tfrac12\mu_0J^2s\ \Rightarrow\ p=C-\tfrac14\mu_0J^2s^2 .$$
$p(a)=0$ gives $C=\frac14\mu_0J^2a^2$, so
$$p(s)=\tfrac14\mu_0J^2(a^2-s^2),\qquad 0\le s\le a,$$
which is positive inside, as a pressure must be. $\square$

## Final results
- $\mathbf B=\frac12\mu_0Js\,\mathbf e_\phi$ for $s\le a$.
- $\mathbf F=-\frac12\mu_0J^2s\,\mathbf e_s$ (inward).
- $p(s)=\frac14\mu_0J^2(a^2-s^2)$.

## Check output (`IB_electromagnetism_sheet-2_qx18_check.py`)
```
0 [2.27373675e-17 4.54747351e-17] 0.0
0.3 [4.54747351e-17 1.50000000e-01] 0.15
0.7 [1.13686838e-17 3.50000000e-01] 0.35
0.95 [-1.27897692e-17  4.75000000e-01] 0.475
all checks passed
```

## Confidence
High.
