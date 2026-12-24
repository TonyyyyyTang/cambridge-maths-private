# IB/numerical-analysis/sheet-2/qx11

## Source locator
```
archive: private/raw/sheets/IB/numerical-analysis/2023-24/sheet-2.pdf
pages: [2]
original_question: 11
url: https://web.archive.org/web/20240805135921id_/http://www.damtp.cam.ac.uk/user/examples/B13b.pdf
```

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
This question concerns the predictor-corrector pair
\[
\begin{aligned}
\boldsymbol y_{n+3}^{\mathrm P}&=-\tfrac12\boldsymbol y_n+3\boldsymbol y_{n+1}-\tfrac32\boldsymbol y_{n+2}+3h\boldsymbol f(t_{n+2},\boldsymbol y_{n+2}),\\
\boldsymbol y_{n+3}^{\mathrm C}&=\tfrac1{11}[2\boldsymbol y_n-9\boldsymbol y_{n+1}+18\boldsymbol y_{n+2}+6h\boldsymbol f(t_{n+3},\boldsymbol y_{n+3})].
\end{aligned}
\]
Show that both methods are third order, and that the estimate of the error of the corrector formula by Milne's device has the value $\frac6{17}|\boldsymbol y_{n+3}^{\mathrm P}-\boldsymbol y_{n+3}^{\mathrm C}|$.
```
