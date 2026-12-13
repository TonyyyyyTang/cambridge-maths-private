"""Audit check for IB/2012/P3/q21H (fresh auditor, Claude Opus 5.5)."""
import itertools
import numpy as np
from scipy.optimize import linprog

idx = [(i, j) for i in range(3) for j in range(3)]
# Standard form: 6 equality rows (col j: sum_i x_ij + s_j = 1 ; row i: sum_j x_ij - t_i = 1)
A = np.zeros((6, 15))
for k, (i, j) in enumerate(idx):
    A[j, k] = 1          # column constraint j
    A[3 + i, k] = 1      # row constraint i
for j in range(3):
    A[j, 9 + j] = 1      # s_j
for i in range(3):
    A[3 + i, 12 + i] = -1  # t_i
print("rank of standard-form matrix:", np.linalg.matrix_rank(A))

def col(i, j):
    return idx.index((i, j))

xhalf = [(0, 0), (0, 1), (1, 1), (1, 2), (2, 0), (2, 2)]
print("rank of columns of the 6 positive x_ij in the half point:",
      np.linalg.matrix_rank(A[:, [col(*p) for p in xhalf]]), "(6 would be needed for basic)")
for name, perm in [("identity", [(0, 0), (1, 1), (2, 2)]), ("cyclic", [(0, 1), (1, 2), (2, 0)])]:
    B = [col(*p) for p in perm] + [9, 10, 11]
    AB = A[:, B]
    xB = np.linalg.solve(AB, np.ones(6))
    print(name, "basis {x's, s1,s2,s3}: det", round(np.linalg.det(AB), 6), "x_B =", np.round(xB, 12),
          "positives:", int(np.sum(xB > 1e-12)), "of 6 -> degenerate")
# half point = average of the two permutation matrices
X = np.zeros((3, 3)); [X.__setitem__(p, 0.5) for p in xhalf]
I = np.eye(3); C = np.zeros((3, 3)); [C.__setitem__(p, 1) for p in [(0, 1), (1, 2), (2, 0)]]
assert np.allclose(X, (I + C) / 2)
print("x = (I + cyclic)/2 verified")

rng = np.random.default_rng(20261213)
A_ub = []; b_ub = []
for j in range(3):
    r = np.zeros(9); r[[col(i, j) for i in range(3)]] = 1; A_ub.append(r); b_ub.append(1)
for i in range(3):
    r = np.zeros(9); r[[col(i, j) for j in range(3)]] = -1; A_ub.append(r); b_ub.append(-1)
A_ub = np.array(A_ub); b_ub = np.array(b_ub)

# every feasible point has total mass 3 (so all constraints tight)
for sgn in [1, -1]:
    r = linprog(sgn * np.ones(9), A_ub=A_ub, b_ub=b_ub, bounds=[(0, None)] * 9, method="highs")
    print("total mass", "min" if sgn == 1 else "max", "=", sgn * r.fun)

def dual(cm, signs):
    # variables lam1..3, mu1..3 ; maximise sum lam - sum mu  s.t. lam_i - mu_j <= c_ij
    Au = []; bu = []
    for i in range(3):
        for j in range(3):
            r = np.zeros(6); r[i] = 1; r[3 + j] = -1; Au.append(r); bu.append(cm[i, j])
    obj = -np.r_[np.ones(3), -np.ones(3)]
    bnds = [(0, None)] * 6 if signs else [(None, None)] * 6
    r = linprog(obj, A_ub=np.array(Au), b_ub=np.array(bu), bounds=bnds, method="highs")
    return -r.fun

def potentials_exist(cm):
    # feasibility of lam_i - lam_j <= c_ij - c_jj
    Au = []; bu = []
    for i in range(3):
        for j in range(3):
            if i != j:
                r = np.zeros(3); r[i] = 1; r[j] = -1; Au.append(r); bu.append(cm[i, j] - cm[j, j])
    r = linprog(np.zeros(3), A_ub=np.array(Au), b_ub=np.array(bu), bounds=[(None, None)] * 3, method="highs")
    return r.status == 0

cnt_opt = cnt_not = 0
for trial in range(3000):
    cm = rng.uniform(0.1, 5, (3, 3))
    if trial % 3 == 0:  # make identity optimal more often
        cm[np.diag_indices(3)] *= 0.2
    r = linprog(cm.flatten(), A_ub=A_ub, b_ub=b_ub, bounds=[(0, None)] * 9, method="highs")
    pv = r.fun
    perm_min = min(sum(cm[i, p[i]] for i in range(3)) for p in itertools.permutations(range(3)))
    assert abs(pv - perm_min) < 1e-8
    d1 = dual(cm, True); d2 = dual(cm, False)
    assert abs(d1 - pv) < 1e-7 and abs(d2 - pv) < 1e-7, (pv, d1, d2)
    id_opt = abs(np.trace(cm) - pv) < 1e-9
    assert id_opt == potentials_exist(cm), cm
    cnt_opt += id_opt; cnt_not += (not id_opt)
print(f"3000 random c: LP opt = best permutation; D (signed) = D (free) = P; "
      f"identity optimal <=> potentials exist (identity optimal in {cnt_opt}, not in {cnt_not})")
