# IB/markov-chains/sheet-2/qx09

## Source locator
archive: private/raw/sheets/IB/markov-chains/2012-13/sheet-2.pdf
pages: [3]
original_question: 17

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
In the classic coupon-collector problem a collector seeks to obtain a complete set of $n$ coupons, or prizes. Each box of cereal that the collector buys is equally likely to contain one of the $n$ prizes. Let’s consider a slightly more complicated model. Suppose $n=3$, and the prizes are A, B and C and cereal boxes are of 3 types, distinguishable by their outer packaging. In box type $\boxed{\mathrm{AB}}$ the prize is equally likely to be A or B. In box type $\boxed{\mathrm{BC}}$ the prize is equally likely to be B or C. Similarly, in box type $\boxed{\mathrm{AC}}$ the prize is equally likely to be A or C. The aim is to collect $N$ complete sets and minimize the leftovers. Clearly, we need to buy at least $3N$ boxes.

Suppose the collector has reached a point at which she has $m$ complete sets, with $i$ A, $j$ B and 0 C as leftovers, $i\ge j$. Obviously she should buy box type $\boxed{\mathrm{BC}}$. Similarly, she always buys the box type that has the two prizes that are least represented amongst her leftovers. Represent the state of the leftovers as a Markov chain, prove it is recurrent and that as $N\to\infty$ the expected number of leftovers at the point she completes the $N$th complete set tends to the golden ratio $\tfrac12(1+\sqrt5)$.

[\emph{Hint: In representing the process by a Markov chain you should see that it is enough to take the state to be the current number of leftovers. For if this number is even then the state must be of the form $(i,i,0)$, and if odd of the form $(i+1,i,0)$, $i=0,1,\ldots$.}]
```
