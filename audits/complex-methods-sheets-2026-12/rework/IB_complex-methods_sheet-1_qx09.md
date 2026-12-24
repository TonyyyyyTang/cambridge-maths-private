Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

transcription: ok (compared word for word with question 9 on page 2 of the 2025-26 sheet 1; the only difference is the upright printed i against italic i).

## Labels
Quadrants 1-4 inside the unit circle are regions 1,2,3,4; the same quadrants outside the circle are 5,6,7,8.
A point off the three curves is located by the signs (X,Y,R) of (x, y, |z|^2-1), and the eight sign triples are exactly the eight regions (each non-empty and connected).

## f(z) = (z-1)/(z+1)
For z = x+iy, z != -1, multiply by the conjugate of z+1:
 f(z) = (|z|^2 - 1 + 2iy)/|z+1|^2.
Also |z+1|^2 - |z-1|^2 = 4x, so |f(z)| < 1 iff x > 0, and |f(z)| > 1 iff x < 0.
Hence the signs transform as (X,Y,R) -> (R, Y, -X), which is a bijection of the eight triples.
So f maps each region into a single region, distinct regions into distinct regions.
Onto: z = -1 is on a boundary, so f is defined on every region. For w in a region, w != 1, so z = (1+w)/(1-w) exists, z != -1 and f(z) = w. This z is not on a boundary curve: x=0, y=0, |z|=1 would force |w|=1, Im w=0, Re w=0 respectively. So z is in some region, which must be the one whose triple maps to that of w. Hence each region maps onto its image, and f permutes the regions.

Action: 1 (+,+,-) -> (-,+,-) 2; 2 -> (-,+,+) 6; 6 -> (+,+,+) 5; 5 -> (+,+,-) 1; 4 (+,-,-) -> (-,-,-) 3; 3 -> (-,-,+) 7; 7 -> (+,-,+) 8; 8 -> (+,-,-) 4.
Permutation: (1 2 6 5)(3 7 8 4), order 4.

## g(z) = (z-i)/(z+i)
 g(z) = (|z|^2 - 1 - 2ix)/|z+i|^2, and |z+i|^2 - |z-i|^2 = 4y, so |g| < 1 iff y > 0.
Signs: (X,Y,R) -> (R, -X, -Y), again a bijection of triples. The pole -i and the omitted value 1 are on boundaries, and the inverse z = i(1+w)/(1-w) is not on a boundary when w is not, so g also permutes the regions.
Action: 1 (+,+,-) -> (-,-,-) 3; 3 -> (-,+,+) 6; 6 -> (+,+,-) 1; 4 (+,-,-) -> (-,-,+) 7; 7 -> (+,+,+) 5; 5 -> (+,-,-) 4; 2 (-,+,-) -> itself; 8 (+,-,+) -> itself.
Permutation: (1 3 6)(4 7 5), with regions 2 and 8 each mapped onto themselves; order 3.
Consistency: the fixed points of g are (1-i)(1 +- sqrt3)/2, one in region 8 and one in region 2.

## Final answers
f: (1 2 6 5)(3 7 8 4). g: (1 3 6)(4 7 5)(2)(8).

## Check output
```
identities ok
f=(z-1)/(z+1) exact samples 39954 permutation {1: 2, 2: 6, 3: 7, 4: 3, 5: 1, 6: 5, 7: 8, 8: 4} cycles [(1, 2, 6, 5), (3, 7, 8, 4)]
g=(z-i)/(z+i) exact samples 39950 permutation {1: 3, 2: 2, 3: 6, 4: 7, 5: 4, 6: 1, 7: 5, 8: 8} cycles [(1, 3, 6), (2,), (4, 7, 5), (8,)]
all ok
```

Confidence: very high (99%).
