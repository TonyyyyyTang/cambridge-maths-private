# IB/statistics/sheet-2/qx20: blind solution

Assumption not stated in the question: the $X_i$ are independent. Convention: $0\log0=0$.

## The test statistic
The likelihood is $L(\lambda)=\prod_i e^{-\lambda_i}\lambda_i^{x_i}/x_i!$.

**General alternative.** The factors are maximised separately. For $x_i>0$, $-\lambda_i+x_i\log\lambda_i$ is concave with derivative $-1+x_i/\lambda_i$, so $\hat\lambda_i=x_i$. For $x_i=0$ the supremum of $e^{-\lambda_i}$ is 1, at (or as $\lambda_i\downarrow$) 0, which agrees with $\hat\lambda_i=x_i$ and the convention.

**Under $H_0$.** $-n\lambda+\left(\sum x_i\right)\log\lambda$ is maximised at $\hat\lambda=\bar x$.

The generalized likelihood ratio is
$$\Lambda=\frac{\sup_{H_1}L}{\sup_{H_0}L}=\prod_i\frac{e^{-x_i}x_i^{x_i}}{e^{-\bar x}\bar x^{x_i}}=\prod_i\left(\frac{x_i}{\bar x}\right)^{x_i},$$
because $\sum_i(x_i-\bar x)=0$. The test rejects $H_0$ for large $\Lambda$, equivalently for large values of
$$2\log\Lambda=2\sum_ix_i\log(x_i/\bar x).$$
(If $\bar x=0$ all data are zero, $\Lambda=1$ and $H_0$ is not rejected.)

## Approximation
Put $x_i=\bar x+\delta_i$, so $\sum\delta_i=0$. When the $\delta_i/\bar x$ are small (as is typical under $H_0$ with a large mean),
$$(\bar x+\delta_i)\log\left(1+\frac{\delta_i}{\bar x}\right)=(\bar x+\delta_i)\left(\frac{\delta_i}{\bar x}-\frac{\delta_i^2}{2\bar x^2}+\cdots\right)=\delta_i+\frac{\delta_i^2}{2\bar x}+O\!\left(\frac{\delta_i^3}{\bar x^2}\right).$$
Summing, the linear terms cancel, and
$$2\sum_ix_i\log\frac{x_i}{\bar x}\approx\frac1{\bar x}\sum_i(x_i-\bar x)^2 .\qquad\square$$

## Data $(3,5,1,6,5)$
$n=5$, $\sum x_i=20$, $\bar x=4$.
- Exact form: $2\left[3\log\frac34+10\log\frac54+\log\frac14+6\log\frac32\right]\approx4.83$.
- Approximate form: $\frac14(1+1+9+4+1)=4$.

$H_1$ has 5 free parameters and $H_0$ has 1, so by Wilks' theorem the statistic is approximately $\chi^2_4$ under $H_0$. The upper 5% point is 9.49 (10%: 7.78). Both values are well below it, with p-values about 0.31 and 0.41 (the mean of $\chi^2_4$ is 4). So we do not reject $H_0$: the data are consistent with a common Poisson mean, estimated by $\hat\lambda=4$. With only five small counts the test has little power, so this is not strong evidence that the means are equal.

The $\chi^2$ approximation is rough for means near 4. The exact conditional test (given total 20 the counts are multinomial with equal cells) gives p = 0.36 and 0.44, the same conclusion.

## Final results
- $2\log\Lambda=2\sum x_i\log(x_i/\bar x)\approx\frac1{\bar x}\sum(x_i-\bar x)^2$.
- Data: 4.83 (exact form), 4 (approximation), against $\chi^2_4(5\%)=9.49$; do not reject $H_0$.

## Check output (`IB_statistics_sheet-2_qx20_check.py`)
```
2log ratio numeric 4.829771166631701 formula 4.829771166631701 quadratic 4.0
p chi2_4 0.30521415689725384
p chi2_4 0.40600584970983794
5%,10% points [9.48772904 7.77944034]
1 15.550194471408144 16.0 -0.4498055285918561
0.1 0.15941646187771696 0.16 -0.5835381222830393
0.01 0.0015994016645718978 0.0015999999999999604 -0.5983354280625872
total 1.0000000000000029 exact conditional p: LR 0.36120679817228785 quadratic 0.4405395228755174
```

## Confidence
High.
