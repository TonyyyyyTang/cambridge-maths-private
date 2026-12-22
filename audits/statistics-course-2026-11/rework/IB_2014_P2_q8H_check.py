from fractions import Fraction as F
import math
from scipy.stats import chi2, chi2_contingency
O = [[25,25],[31,19]]
R = [sum(r) for r in O]; C = [sum(c) for c in zip(*O)]; N = sum(R)
E = [[F(R[i]*C[j], N) for j in range(2)] for i in range(2)]
assert E == [[28,22],[28,22]]
T = sum((O[i][j]-E[i][j])**2/E[i][j] for i in range(2) for j in range(2))
assert T == F(225,154)
G = 2*sum(O[i][j]*math.log(O[i][j]/E[i][j]) for i in range(2) for j in range(2))
s = chi2_contingency(O, correction=False); g = chi2_contingency(O, correction=False, lambda_="log-likelihood")
y = chi2_contingency(O, correction=True)
assert abs(s[0]-float(T)) < 1e-12 and s[2] == 1 and abs(g[0]-G) < 1e-12
z = (31/50-25/50)/math.sqrt(.56*.44*(2/50)); assert abs(z*z-float(T)) < 1e-12
for k, v in {1:3.84, 2:5.99, 3:7.82, 4:9.49}.items(): assert abs(chi2.isf(.05,k)-v) < 0.006
assert max(T, G, y[0]) < 3.84
print("Pearson", T, float(T), "p", s[1], "| 2 log Lambda", G, "p", g[1], "| Yates", y[0])
print("PASS: statistic 225/154 < 3.84 on 1 df; do not reject")
