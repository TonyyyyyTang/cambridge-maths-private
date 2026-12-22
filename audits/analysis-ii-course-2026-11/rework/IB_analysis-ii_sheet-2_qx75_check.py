from itertools import combinations
# Cells of R cut at 0,1,2: index 0 = (-inf,0), 1={0}, 2=(0,1), 3={1}, 4=(1,2), 5={2}, 6=(2,inf).
cells=range(7); pos={0:1,1:3,2:5}
listed={frozenset(cells)}
for b in pos.values():
    listed|={frozenset(range(0,b)),frozenset(range(0,b+1)),frozenset(range(b,7)),frozenset(range(b+1,7))}
for a in pos.values():
    for b in pos.values():
        if a<=b:
            listed|={frozenset(range(a,b+1)),frozenset(range(a,b)),frozenset(range(a+1,b+1)),frozenset(range(a+1,b))}
count=0
for r in range(8):
    for s in combinations(cells,r):
        S=frozenset(s)
        between=all(z in S for x in S for y in S for z in range(x,y+1))
        assert between==(S in listed); count+=between
# the empty set and every one-point set are listed
assert frozenset() in listed and all(frozenset([p]) in listed for p in pos.values())
print("PASS betweenness <=> one of the nine forms for all 128 unions of cells;",count,"intervals")
