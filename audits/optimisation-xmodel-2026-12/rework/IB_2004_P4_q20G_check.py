"""Numerical verification for IB/2004/P4/q20G (min and max of sum x_i^c on simplex)."""
import random

rng = random.Random(2004)
for n in [1, 2, 3, 5, 10]:
    for c in [0.1, 0.25, 0.5, 0.75, 0.9]:
        expected_min = 1.0
        expected_max = n ** (1.0 - c)
        # Check vertices and equal point
        for k in range(n):
            v = [1.0 if i == k else 0.0 for i in range(n)]
            assert abs(sum(x**c for x in v) - expected_min) < 1e-12
        eq = [1.0 / n] * n
        assert abs(sum(x**c for x in eq) - expected_max) < 1e-12
        # Random simplex points
        for _ in range(2000):
            w = [rng.random() ** 3 for _ in range(n)]
            x = [wi / sum(w) for wi in w]
            val = sum(xi**c for xi in x)
            assert val >= expected_min - 1e-12
            assert val <= expected_max + 1e-12
            if n > 1 and max(x) < 1.0 - 1e-9:
                assert val > expected_min
            if n > 1 and max(abs(xi - 1.0/n) for xi in x) > 1e-6:
                assert val < expected_max
print("Verified min = 1 (attained at e_1,...,e_n) and max = n^(1-c) (attained at (1/n,...,1/n)) across n in {1,2,3,5,10} and c in {0.1,0.25,0.5,0.75,0.9}.")
print("ALL CHECKS PASSED")
