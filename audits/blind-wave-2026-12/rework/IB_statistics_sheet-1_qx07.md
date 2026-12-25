# IB/statistics/sheet-1/qx07 — blind solution

**Statement.** The original page was opened. It does print $\pi_{\lambda|Z}$ in the first formula and $\pi_{\lambda|X}$ in the second. The $Z$ is a misprint for $X$; there is no $Z$ in the question. The numbers are correct.

**Solution.** Given $\lambda$, the counts $X_1,\dots,X_5$ are independent Poisson($\lambda$). With $\sum x_i=3+1+4+6+2=16$,
$$f_{X|\lambda}(x\mid\lambda)=\prod_{i=1}^5\frac{e^{-\lambda}\lambda^{x_i}}{x_i!}=C\,e^{-5\lambda}\lambda^{16},\qquad C=\frac1{\prod x_i!}\ \text{(free of }\lambda).$$
By Bayes' theorem $\pi_{\lambda|X}(\lambda\mid x)\propto\pi_\lambda(\lambda)e^{-5\lambda}\lambda^{16}$, and $C$ cancels on normalising. The two weights are
$$w_1=0.4\,e^{-5}=0.0026952,\qquad w_{1.5}=0.6\,e^{-7.5}(1.5)^{16}=0.6\times0.00055308\times656.841=0.217973 .$$
Hence
$$\pi_{\lambda|X}(1\mid x)=\frac{w_1}{w_1+w_{1.5}}=\frac1{1+\frac32e^{-2.5}(1.5)^{16}}=\frac1{1+80.875}=0.01221\ldots=0.012\ \text{(3 d.p.)},$$
$$\pi_{\lambda|X}(1.5\mid x)=1-0.01221\ldots=0.98779\ldots=0.988\ \text{(3 d.p.)}.$$
These are the only two values with positive prior mass, so this is the whole posterior distribution. $\square$

## Final results
- $\pi_{\lambda|X}(1\mid x)=\big(1+\tfrac32e^{-2.5}1.5^{16}\big)^{-1}\approx0.0122$, $\pi_{\lambda|X}(1.5\mid x)\approx0.9878$.
- Subscript $Z$ should be $X$.

## Check output
    likelihoods [3.24939574e-08 1.75196952e-06] posterior [0.01221372 0.98778628] ratio 53.91677908398975 53.9167790839898
    simulation P(lambda=1|sum=16)=0.0120 +- 0.0006

Confidence: high.
