Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/methods/sheet-3/qx12

Transcription against sheet-3.pdf page 2, question 12: ok.

## Solution

Use Cartesian components and the summation convention, with $|\mathbf v|<c$ and $\phi,\mathbf A$ continuously differentiable. In the Lagrangian $\mathbf r$ and $\mathbf v$ are independent arguments. The Euler-Lagrange equations are $\dfrac{d}{dt}\dfrac{\partial L}{\partial v_i}=\dfrac{\partial L}{\partial x_i}$.

*Momentum.* As $\gamma^{-1}=(1-v_jv_j/c^2)^{1/2}$,
$$\frac{\partial\gamma^{-1}}{\partial v_i}=-\frac{v_i}{c^2}\Big(1-\frac{v^2}{c^2}\Big)^{-1/2}=-\frac{\gamma v_i}{c^2},\qquad\text{so}\qquad \frac{\partial L}{\partial v_i}=m_0\gamma v_i+qA_i.$$

*Its time derivative.* $A_i$ is evaluated at $(\mathbf r(t),t)$, so along the path
$$\frac d{dt}\frac{\partial L}{\partial v_i}=\frac d{dt}(m_0\gamma v_i)+q\left(\frac{\partial A_i}{\partial t}+v_j\frac{\partial A_i}{\partial x_j}\right).$$

*Right-hand side.* $\gamma$ does not depend on $\mathbf r$, so
$$\frac{\partial L}{\partial x_i}=-q\frac{\partial\phi}{\partial x_i}+qv_j\frac{\partial A_j}{\partial x_i}.$$

*Combine.*
$$\frac d{dt}(m_0\gamma v_i)=q\left(-\frac{\partial\phi}{\partial x_i}-\frac{\partial A_i}{\partial t}\right)+qv_j\left(\frac{\partial A_j}{\partial x_i}-\frac{\partial A_i}{\partial x_j}\right).$$
The first bracket is $E_i$. For the second,
$$[\mathbf v\times(\nabla\times\mathbf A)]_i=\epsilon_{ijk}\epsilon_{klm}v_j\partial_lA_m=(\delta_{il}\delta_{jm}-\delta_{im}\delta_{jl})v_j\partial_lA_m=v_j\partial_iA_j-v_j\partial_jA_i.$$
Hence
$$\frac{d}{dt}(m_0\gamma\mathbf v)=q(\mathbf E+\mathbf v\times\mathbf B).\qquad\blacksquare$$
Every step is an equality, so the two sets of equations are equivalent.

## Final answers
- Canonical momentum $\partial L/\partial\mathbf v=m_0\gamma\mathbf v+q\mathbf A$; the Euler-Lagrange equations are exactly the stated equation of motion, verified with no correction needed.

## Check output
```
PASS IB/methods/sheet-3/qx12: Euler-Lagrange equations equal d(m0 gamma v)/dt = q(E + v x B)
```

Confidence: high.

Exposure: none.
