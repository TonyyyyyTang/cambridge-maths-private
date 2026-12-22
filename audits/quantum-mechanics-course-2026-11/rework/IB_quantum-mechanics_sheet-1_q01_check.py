"""Photoelectric data: solve hc/lambda = W + K for h and W."""
import numpy as np
c, e = 3.0e8, 1.602e-19
lam, K = np.array([3e-7, 5e-7]), np.array([2.1, .5])
h, W = np.linalg.solve(np.column_stack([c/lam, [-1, -1]]), K)   # eV s, eV
assert np.isclose(h, 4.0e-15) and np.isclose(W, 1.9)
assert np.isclose(h*e, 6.408e-34, rtol=1e-3) and np.isclose(W*e, 3.04e-19, rtol=2e-3)
assert np.isclose(h*c/W, 6.316e-7, rtol=1e-3)
assert abs(h*e/6.626e-34 - 1) < .04
print(f"PASS h = {h:.3e} eV s = {h*e:.3e} J s; W = {W:.3f} eV = {W*e:.3e} J")
