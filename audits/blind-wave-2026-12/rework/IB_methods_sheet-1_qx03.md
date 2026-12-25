# Blind rework: IB/methods/sheet-1/qx03

Assumption used (implicit in the statement): for each t, theta(.,t) is analytic in x on the whole complex plane, since condition 2 evaluates it at x+it.

## (a)
theta is 1-periodic in x, so
  theta(x,t) = sum_{n in Z} a_n(t) e^{2 pi i n x},  a_n(t) = int_0^1 theta(x,t) e^{-2 pi i n x} dx.
As theta is entire and 1-periodic it is a holomorphic function of e^{2 pi i x} on C\{0}; the Laurent expansion shows the series also holds, absolutely and locally uniformly, for complex x, so x -> x+it is allowed termwise.

## (b)
Condition 2:
  sum a_n e^{-2 pi n t} e^{2 pi i n x} = e^{pi t} sum a_n e^{2 pi i (n-1)x} = e^{pi t} sum a_{n+1} e^{2 pi i n x}.
Uniqueness of coefficients gives a_{n+1} = e^{-(2n+1) pi t} a_n for all n in Z. Since (n+1)^2 - n^2 = 2n+1, e^{pi n^2 t} a_n is independent of n, so a_n = a_0 e^{-pi n^2 t} (all n, positive and negative).
Condition 3: int_0^1 theta dx = a_0 = 1. Hence

  theta(x,t) = sum_{n in Z} e^{-pi n^2 t + 2 pi i n x} = 1 + 2 sum_{n>=1} e^{-pi n^2 t} cos(2 pi n x).

Convergence: |term| = e^{-pi n^2 t - 2 pi n Im x}.
- t>0: the quadratic dominates, so the series converges absolutely, uniformly for t>=delta>0 and |Im x|<=R, for every x.
- t=0: terms have modulus 1 for real x (and are >=1 for all n of one sign for any complex x): not tending to 0, divergent.
- t<0: terms are unbounded, divergent.
So it converges exactly for t>0 (Re t>0 if t is allowed to be complex).

## (c)
For t>0 every termwise derivative multiplies terms by a polynomial in n, and the resulting series still converge uniformly on t>=delta, |Im x|<=R; so termwise differentiation is justified.
  d/dt: factor -pi n^2.   (1/4pi) d^2/dx^2: factor (2 pi i n)^2/(4 pi) = -pi n^2.
These agree term by term, hence theta_t = theta_xx/(4 pi).

## (d*)
Formally t=0 gives sum_n e^{2 pi i n x}, the Fourier series of the periodic delta function. Claim:

  lim_{t->0+} theta(x,t) = sum_{m in Z} delta(x-m)   (in the sense of distributions).

Proof. Let phi be smooth and 1-periodic, phi = sum c_n e^{2 pi i n x}, sum|c_n|<infinity. For t>0, int_0^1 theta phi dx = sum_n c_{-n} e^{-pi n^2 t} -> sum_n c_n = phi(0) by dominated convergence. This is the action of the unit comb on one period.

Pointwise picture (Poisson summation). Let psi(x,t) = t^{-1/2} sum_m e^{-pi (x-m)^2/t}. It is smooth, 1-periodic, with Fourier coefficients t^{-1/2} int_R e^{-pi x^2/t - 2 pi i k x} dx = e^{-pi k^2 t}, so psi=theta. Hence for real x: theta -> 0 as t->0+ if x is not an integer, theta ~ t^{-1/2} -> +infinity if x is an integer, while theta>0 and its integral over a period stays 1. The limit is not an ordinary function.

## Final results
- theta = sum_{n in Z} a_n(t) e^{2 pi i n x}; a_n = e^{-pi n^2 t}.
- Converges iff t>0.
- Heat equation holds (diffusivity 1/(4 pi)).
- Initial value: Dirac comb sum_m delta(x-m) (0 off the integers, +infinity at them).

## Check output
```
t 0.01 weak integral 2.700619232 phi(0) 2.718281828 theta(0.3) 5.2555e-12
t 0.001 weak integral 2.718059747 phi(0) 2.718281828 theta(0.3) 5.0831e-122
t 0.0001 weak integral 2.718279554 phi(0) 2.718281828 theta(0.3) 1.1515e-1226
ALL PASS
```

## Confidence
High.
