"""Exact rational verification for IB/2001/P4/q5D (coin-toss betting zero-sum game)."""
from fractions import Fraction

# Player I moves: (H_action, T_action) in {(P,P), (P,B), (B,P), (B,B)}
# Player II moves: F (fold), C (call)
moves_I = [("P", "P"), ("P", "B"), ("B", "P"), ("B", "B")]
moves_II = ["F", "C"]

def payoff_entry(mI, mII):
    total = Fraction(0)
    for coin_idx, coin in enumerate(["H", "T"]):
        actI = mI[coin_idx]
        if actI == "P":
            pay = Fraction(-1)
        else:  # Bet
            if mII == "F":
                pay = Fraction(1)
            else:  # Call
                pay = Fraction(2) if coin == "H" else Fraction(-2)
        total += Fraction(1, 2) * pay
    return total

A = [[payoff_entry(mI, mII) for mII in moves_II] for mI in moves_I]
print("Payoff matrix A (rows: PP, PB, BP, BB; cols: F, C):")
for label, row in zip(moves_I, A):
    print(f"  {label}: {[str(x) for x in row]}")

assert A == [
    [Fraction(-1), Fraction(-1)],
    [Fraction(0), Fraction(-3, 2)],
    [Fraction(0), Fraction(1, 2)],
    [Fraction(1), Fraction(0)],
]

# Optimal strategies and value
p = [Fraction(0), Fraction(0), Fraction(2, 3), Fraction(1, 3)]
q = [Fraction(1, 3), Fraction(2, 3)]
v = Fraction(1, 3)

assert sum(p) == 1 and all(x >= 0 for x in p)
assert sum(q) == 1 and all(x >= 0 for x in q)

pA = [sum(p[i] * A[i][j] for i in range(4)) for j in range(2)]
Aq = [sum(A[i][j] * q[j] for j in range(2)) for i in range(4)]
print(f"p*^T A = {[str(x) for x in pA]} (all >= {v})")
print(f"A q*   = {[str(x) for x in Aq]} (all <= {v})")
assert all(x >= v for x in pA)
assert all(x <= v for x in Aq)
assert Aq[0] < v and Aq[1] < v  # forces p1 = p2 = 0 => unique optimal p*
print("ALL CHECKS PASSED")
