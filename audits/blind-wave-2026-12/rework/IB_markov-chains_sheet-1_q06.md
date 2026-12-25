# IB/markov-chains/sheet-1/q06 (blind rework, Claude Opus 5.6)

Label the vertices 0, 1, 2 (mod 3) in clockwise order, start at 0, and let each hop be +1 with probability p and -1 with probability q = 1 - p, independently.

**General formula.** Let S_n be the sum of the first n steps and w = e^{2 pi i/3}. Since 1 + w^m + w^{2m} equals 3 if 3 | m and 0 otherwise,

P(S_n = 0 mod 3) = (1/3) E[1 + w^{S_n} + w^{2S_n}] = (1/3)(1 + a^n + b^n),

where, by independence of the steps, a = E[w^{step}] = p w + q w^{-1} and b = E[w^{2 step}] = p w^2 + q w^{-2} = conj(a). (1, a, b are the eigenvalues of the transition matrix.)
Here a = -(p+q)/2 + i(p-q) sqrt3/2 = -1/2 + i(p-q) sqrt3/2.

**Symmetric case**, p = q = 1/2: a = b = -1/2, so

P(back after n hops) = 1/3 + (2/3)(-1/2)^n.

(Alternatively p_{n+1} = (1 - p_n)/2, p_0 = 1: the flea is home at time n+1 iff it is away at time n and then picks home, probability 1/2.)

**Biased case**, p = 2/3, q = 1/3: p - q = 1/3, so
a = -1/2 + i/(2 sqrt3) = -(1/sqrt3) e^{-i pi/6} = (1/sqrt3) e^{5 pi i/6}, b = conj(a). Hence a^n + b^n = 2 * 3^{-n/2} cos(5 pi n/6), and

P(back after n hops) = 1/3 + (2/3) 3^{-n/2} cos(5 pi n/6) = 1/3 + (2/3)(-1/sqrt3)^n cos(n pi/6).

(The two forms agree because cos(n pi - n pi/6) = (-1)^n cos(n pi/6).) Checks: n = 0 gives 1; n = 1 gives 1/3 - (2/3)(1/sqrt3)(sqrt3/2) = 0; n = 2 gives 1/3 + (2/9)(1/2) = 4/9 = 2pq; n = 3 gives 1/3 = p^3 + q^3. The formula depends only on |p - q|, so exchanging clockwise and anticlockwise changes nothing.

## Final results
- Symmetric: 1/3 + (2/3)(-1/2)^n.
- Biased: 1/3 + (2/3) 3^{-n/2} cos(5 pi n/6) = 1/3 + (2/3)(-1)^n 3^{-n/2} cos(n pi/6).

## Check output
both formulae match exact recursion n=0..39; biased first values ['1', '0', '4/9', '1/3', '8/27', '10/27', '25/81']

Confidence: high. No problem in the statement (the hint is correct; the eigenvalues are minus the hinted numbers).
